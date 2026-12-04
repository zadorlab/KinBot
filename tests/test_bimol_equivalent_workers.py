"""Queued L0 workers receive equivalent-H choices for every calculator."""
import copy
import pickle
from pathlib import Path
from unittest.mock import Mock

import numpy as np
import pytest

from kinbot import bimol
from kinbot.parameters import Parameters
from kinbot.qc import QuantumChemistry
from tests.test_bimol_observed_abstraction import (
    _reactants, _enumerate, _transferred_product)


@pytest.mark.parametrize('calculator, backend', [('gaussian', 'gauss'),
    ('qchem', 'qchem'), ('orca', 'orca'), ('fairchem', 'fc')])
@pytest.mark.parametrize('mode', ['search', 'validation'])
def test_generated_worker_accepts_equivalent_transfer(tmp_path, monkeypatch,
                                                      calculator, backend, mode):
    monkeypatch.chdir(tmp_path)
    species = _reactants('C', '[OH]', 1, 2)
    reaction, = _enumerate(species, tmp_path)
    data = reaction.get_bimol_search_data()
    alternative = next(choice for choice in data['equivalent_bond_changes']
                       if choice['instance'] != reaction.instance)
    product = _transferred_product(species, *alternative['instance'][:2])
    profile = (dict(calculator=calculator, model_path='test-model', device='cpu')
               if calculator == 'fairchem' else
               dict(calculator=calculator, method='hf', basis='sto-3g'))
    par = Parameters('input.json').par
    par.update(bimol=1, l0_profile=profile, queuing='local', queue_job_limit=0)
    submitted = Mock(return_value=0)
    monkeypatch.setattr(QuantumChemistry, 'submit_qc', submitted)
    qc = QuantumChemistry(par)
    if mode == 'search':
        # The optimized starting structure can beat every sampled conformer.
        species.fragA.conformer_geom = [species.fragA.geom + .12]
        species.fragB.conformer_geom = [species.fragB.geom - .15]
        qc.qc_bimol_search(reaction)
    else:
        qc.qc_bimol_irc(reaction, dict(validation_directory='bimol/equivalent',
            candidate={'geometry': species.geom.tolist()}))
    job = submitted.call_args.args[0]
    assert qc.for_job(job).qc == backend

    endpoints = [dict(state=state, converged=True, geometry_angstrom=point.geom.tolist())
                 for state, point in (('reactant', species), ('unexpected', product))]
    monkeypatch.setattr(bimol, '_irc_endpoints', lambda *args: copy.deepcopy(endpoints))
    calculator_factory = Mock(return_value=None)
    monkeypatch.setattr(bimol, 'create_calculator', calculator_factory)
    validate = Mock(wraps=bimol.validate_candidate)
    monkeypatch.setattr(bimol, 'validate_candidate', validate)

    def search(point, conformers_a, conformers_b, instance, formed, broken,
               encounters, calculator, workdir, settings, **kwargs):
        np.testing.assert_array_equal(conformers_a, [species.fragA.geom])
        np.testing.assert_array_equal(conformers_b, [species.fragB.geom])
        checked = validate(point, point.geom, formed, broken, calculator, workdir, settings)
        return 0, [point.geom], dict(candidates=[dict(validation=checked)])

    monkeypatch.setattr(bimol, 'find_ts_candidates', search)
    source = Path(job + '.py')
    assert 'np.str_(' not in source.read_text()
    exec(compile(source.read_text(), str(source), 'exec'), {})
    with Path(job + '.pkl').open('rb') as stream:
        result = pickle.load(stream)['data']
    assert result['status'] == 'normal'
    validation = (result['search']['candidates'][0]['validation'] if mode == 'search'
                  else result['validation'])
    assert validation['valid'] and validation['product_matches_expected']
    assert validate.call_args.args[6]['equivalent_bond_changes'] == data['equivalent_bond_changes']
    assert calculator_factory.call_args.args[0] == backend
    assert Path(job + '.done').read_text() == 'done\n'

def write_force_input(worker, species, conformers_a=None):
    if conformers_a is None:
        conformers_a = [species.fragA.geom.tolist()]
    lines = [f'conformers_a = np.array({conformers_a}, dtype=float)',
             f'conformers_b = np.array({[species.fragB.geom.tolist()]}, dtype=float)']
    for name, point in [('frag_a', species.fragA), ('frag_b', species.fragB), ('species', species)]:
        lines.append(f'{name} = StationaryPoint({name!r}, {point.charge}, {point.mult}, '
                     f'atom={[str(atom) for atom in point.atom]!r})')
    worker.write_text('\n'.join(lines))


@pytest.mark.parametrize('old_pool', ['selected', 'multiple', 'different'])
def test_saved_force_worker_must_have_used_the_selected_pair(tmp_path, monkeypatch, old_pool):
    monkeypatch.chdir(tmp_path)
    species = _reactants('CCO', '[OH]', 1, 2)
    reaction = _enumerate(species, tmp_path)[0]
    directory = Path('bimol', reaction.instance_name)
    directory.mkdir(parents=True)
    a = species.fragA.geom.tolist()
    other = (species.fragA.geom + .1).tolist()
    coords = {'selected': [a], 'multiple': [a, other], 'different': [other]}[old_pool]
    worker = directory / 'ethanol_bimol_guess_sequential.py'
    write_force_input(worker, species, coords)
    if old_pool == 'selected':
        bimol._check_force_search_reactants(species, reaction.instance_name, None)
    else:
        with pytest.raises(ValueError, match='fresh calculation directory'):
            bimol._check_force_search_reactants(species, reaction.instance_name, None)


@pytest.mark.parametrize('sequential', [True, False])
def test_triplet_restart_refuses_saved_singlet_force_worker(tmp_path, monkeypatch, sequential):
    monkeypatch.chdir(tmp_path)
    species = _reactants('C[CH2]', 'C[CH2]', 2, 2)
    species.mult = 1
    reaction = _enumerate(species, tmp_path)[0]
    par = reaction.par
    par['bimol_search_kwargs']['sequential'] = sequential
    monkeypatch.setattr(QuantumChemistry, 'submit_qc', Mock(return_value=0))
    qc = QuantumChemistry(par)
    qc.qc_bimol_search(reaction, sequential=sequential)
    bimol._check_force_search_reactants(species, reaction.instance_name, qc)

    # Both search modes must check the existing worker before polling the
    # singlet results and promoting its saddle and reaction path.
    qc.check_qc = Mock(side_effect=AssertionError('looked up an old calculation'))
    species.mult = 3
    with pytest.raises(ValueError, match='Reactant pair had charge 0 and multiplicity 1.*multiplicity 3'):
        bimol.prepare_bimolecular_reactions(species, par, qc)
    qc.check_qc.assert_not_called()

    species.mult = 1
    species.fragB.charge = 1
    with pytest.raises(ValueError, match='Second fragment had charge 0'):
        bimol._check_force_search_reactants(species, reaction.instance_name, qc)
