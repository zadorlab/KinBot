"""Homolytic-scission thresholds use consistent units and energy references."""
import json
import logging
from pathlib import Path
from types import SimpleNamespace

import pytest

from kinbot import constants, pes, postprocess
from kinbot.parameters import Parameters
from kinbot.reaction_path import read_summary_paths
from kinbot.species_routing import routing_key
from tests import test_complex_mess as complex_output


@pytest.fixture
def output_directory(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    Path('me').mkdir()
    Path('input.json').write_text(json.dumps(dict(
        barrier_threshold=100., high_level=0, rotor_scan=0, multi_conf_tst=0,
        conformer_search=0, me=0, uq=0, epsilon=100., sigma=3.,
        queuing='local')))
    return Parameters('input.json', show_warnings=False).par


def scission_reaction(family):
    parent, reactions = complex_output.TestComplexMESS().reactions(True)
    reaction = reactions[0]
    reaction.instance_name = f'{routing_key(parent)}_{family}_2_3'
    parent.reac_type = [family]
    parent.reac_inst = [[1, 0, 2]]
    parent.reac_name = [reaction.instance_name]
    return parent, reaction


@pytest.mark.parametrize('family', ['hom_sci', 'h2_elim_barrierless'])
def test_scission_l3_summary_references_the_l3_parent(output_directory, family):
    parent, reaction = scission_reaction(family)
    parent.l3energy = -.4 + parent.energy
    reaction.ts.l3energy = parent.l3energy
    reaction.products[0].l3energy = reaction.products[0].energy - .35
    reaction.products[1].l3energy = reaction.products[1].energy
    expected = (sum(product.l3energy + product.zpe for product in reaction.products)
                - parent.l3energy - parent.zpe) * constants.AUtoKCAL
    postprocess.create_summary_file(parent, SimpleNamespace(qc='fc'), output_directory)
    text = Path(f'summary_{routing_key(parent)}.out').read_text()
    success = next(line.split() for line in text.splitlines() if line.startswith('SUCCESS'))
    assert float(success[1]) == pytest.approx(expected, abs=.005)
    assert read_summary_paths(text.splitlines()) == {}


@pytest.mark.parametrize('l3,missing_l3', [(0, None), (1, None), (1, '400')],
                         ids=['L1', 'complete-L3', 'missing-fragment-L3'])
@pytest.mark.parametrize('family', ['hom_sci', 'h2_elim_barrierless'])
def test_lowestpath_uses_fragment_energy_for_scission(output_directory, monkeypatch, l3, missing_l3, family):
    base, reactant = '100', '200'
    products = ['300', '400']
    name = f'{reactant}_{family}_2_3'
    isomerization = f'{base}_intra_H_migration_1_2'
    direct = f'{base}_r12_insertion_1_2'
    for job in (base, reactant):
        Path(job).mkdir()

    # Two routes reach the same fragments. The lower route goes through well 200.
    lines = [f'SUCCESS 9.41 {isomerization} {reactant}',
             f'SUCCESS 25.10 {direct} {" ".join(products)}']
    for saddle in (isomerization, direct):
        lines.append('# kinbot_stereopath ' + json.dumps(
            dict(schema='kinbot.stereopath.v1', id='ordinary', reaction=saddle)))
    Path(f'{base}/summary_{base}.out').write_text('\n' * 5 + '\n'.join(lines) + '\n')
    Path(f'{reactant}/summary_{reactant}.out').write_text(
        '\n' * 5 + f'SUCCESS 6.28 {name} {" ".join(products)}\n')
    energies = {base: (-100., 0.), reactant: (-99.99, 0.),
                isomerization: (-99.985, 0.), direct: (-99.96, 0.),
                products[0]: (-99.98, 0.), products[1]: (0., 0.)}
    l3energies = {base: -110., reactant: -109.9, isomerization: -109.88, direct: -109.81,
                  products[0]: -109.85, products[1]: 0.}
    selected = (l3energies if l3 and missing_l3 is None else
                {key: value[0] for key, value in energies.items()})
    expected = (sum(selected[product] for product in products)
                - selected[base]) * constants.AUtoKCAL

    def l3_energy(job, par):
        if not l3 or job == missing_l3:
            return 0, -1
        return 1, l3energies[job]

    def energy_reader(jobs, job, *args, **kwargs):
        if kwargs.get('with_l3'):
            return (*energies[job], l3_energy(job, None))
        return energies[job]

    captured = {}
    monkeypatch.setattr(pes, 'logger', logging.getLogger('KinBot'), raising=False)
    monkeypatch.setattr(pes, 'ensure_current_run', lambda *args: None)
    monkeypatch.setattr(pes, 'validate_theory_restart', lambda *args: None)
    monkeypatch.setattr(pes, 'get_energy', energy_reader)
    monkeypatch.setattr(pes, 'copy_from_kinbot', lambda *args: None)
    monkeypatch.setattr(pes, 'create_rotdpy_inputs', lambda *args: None)

    def capture_output(par, wells, product_names, saddles, barrierless, *args):
        captured['barrierless'] = barrierless
        captured['saddles'] = saddles

    monkeypatch.setattr(pes, 'create_pesviewer_input', capture_output)
    par = dict(output_directory, L3_calc=l3, single_point_qc='orca', me=0)
    pes.postprocess(par, [base, reactant], 'lowestpath', [base, '_'.join(products)], 14.)
    assert len(captured['barrierless']) == 1
    assert captured['barrierless'][0][:3] == [reactant, name, products]
    assert captured['barrierless'][0][3] == pytest.approx(expected, abs=.01)
    assert [saddle[1] for saddle in captured['saddles']] == [isomerization]


@pytest.mark.parametrize('complete', [False, True])
def test_summary_uses_one_level_for_the_saddle_and_vdw_complex(output_directory, complete):
    parent, reactions = complex_output.TestComplexMESS().reactions()
    parent.reac_inst = [[0], [1]]
    parent.reac_name = [r.instance_name for r in reactions]
    parent.l3energy = parent.energy - .4
    for r in reactions:
        r.ts.l3energy = r.ts.energy - .39
        r.irc_prod.l3energy = r.irc_prod.energy - .41
        for product in r.products:
            product.l3energy = product.energy - .2
    if not complete:
        del reactions[-1].irc_prod.l3energy
    postprocess.create_summary_file(parent, SimpleNamespace(qc='fc'), output_directory)
    text = Path(f'summary_{routing_key(parent)}.out').read_text()
    rows = [line.split() for line in text.splitlines() if line.startswith('SUCCESS')]
    assert len(rows) == 2
    shift = .01 * constants.AUtoKCAL if complete else 0.
    assert float(rows[0][1]) == pytest.approx(35. + shift, abs=.005)
    assert float(rows[0][-2]) == pytest.approx(-1. - shift, abs=.005)
