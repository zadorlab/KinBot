"""Association products suppress only redundant, stereochemically safe searches."""

import json
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock

import numpy as np
import pytest
from rdkit import Chem

from kinbot import bimol, bimol_association, bimol_scission, postprocess
from kinbot.bimol_adducts import enumerate_adducts
from kinbot.species_routing import routing_key
from kinbot.stationary_pt import StationaryPoint
from kinbot.stereo_identity import _molecules
from tests.test_bimol_addition import enumerate_sites, pair


def association_product(substrate='C=C', site=0):
    species = pair(substrate, '[OH]')
    par = enumerate_sites(species).par
    seed = enumerate_adducts(species.reac_obj[site], [species.fragA.geom],
                             [species.fragB.geom])[0]
    product = StationaryPoint('association_product', species.charge, species.mult,
                              atom=species.atom, geom=np.asarray(seed['geom']))
    product.characterize()
    species.bimol_associations = [dict(products=[product], validated=True,
        reaction_energy_kcal=-20., start_distance=4.)]
    return species, par, product


@pytest.mark.parametrize('search', ['scission', 'force'])
@pytest.mark.parametrize('sequential', [True, False])
def test_covered_addition_submits_no_redundant_saddle_search(
        tmp_path, monkeypatch, search, sequential):
    monkeypatch.chdir(tmp_path)
    species, par, product = association_product()
    assert not any(Chem.FindPotentialStereo(mol) for mol in _molecules(product, product.geom))
    bimol_association.skip_covered_reactions(species)
    assert all(getattr(reaction, 'association_covered', None) for reaction in species.reac_obj)
    par = dict(par, bimol_addition_search=search,
               bimol_search_kwargs=dict(sequential=sequential))
    qc = SimpleNamespace(check_qc=Mock(return_value='error'), qc_bimol_search=Mock(),
                         db=SimpleNamespace(select=lambda **kwargs: []))
    bimol.prepare_bimolecular_reactions(species, par, qc)
    assert species.bimol_product_searches == []
    assert getattr(species, 'bimol_pose_searches', []) == []
    assert not qc.check_qc.called
    assert not qc.qc_bimol_search.called
    assert not list(Path('bimol/products').glob('*/result.json'))
    assert species.reac_ts_done == [-998, -998]


def test_product_with_new_stereocentre_keeps_both_face_searches(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    species, par, product = association_product('C=CC', site=2)
    assert any(Chem.FindPotentialStereo(mol) for mol in _molecules(product, product.geom))
    bimol_association.skip_covered_reactions(species)
    assert not any(getattr(reaction, 'association_covered', None) for reaction in species.reac_obj)
    bimol_scission.initialize_product_searches(species,
        dict(par, bimol_addition_search='scission'), None)
    assert species.bimol_product_searches
    assert {state['reaction'].addition_face for state in species.bimol_product_searches} == {0, 1}


def test_summary_labels_association_reaction_energy_and_skipped_search(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    species, par, product = association_product()
    bimol_association.skip_covered_reactions(species)
    postprocess.create_summary_file(species, None, par)
    summary = Path(f'summary_{routing_key(species)}.out').read_text()
    assert 'reaction E + ZPE -20.00 kcal/mol' in summary
    assert 'PST capture approximation (no saddle barrier)' in summary
    assert summary.count('# BARRIERLESS-COVERED') == 2
    assert not any(line.startswith(('FAILED', 'SUCCESS')) for line in summary.splitlines())


@pytest.mark.parametrize('saved_search', ['force', 'scission'])
def test_existing_search_is_restored_even_when_association_covers_its_target(
        tmp_path, monkeypatch, saved_search):
    monkeypatch.chdir(tmp_path)
    species, _, _ = association_product()
    previous = species.reac_obj[0]
    # The existing search can have found an unexpected reaction. It must be
    # restored before MESS decides which identical-endpoint rates to replace.
    if saved_search == 'force':
        path = Path('bimol', previous.instance_name, 'search.json')
        data = dict(status='finished', candidates=[])
    else:
        path = Path('bimol/products/saved_adduct/result.json')
        data = dict(input=dict(parent=previous.instance_name), phase='scission_failed')
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data))
    bimol_association.skip_covered_reactions(species)
    # The covered target is recorded, but its old searches still load before
    # the controller stops at the first missing job.
    assert previous.association_covered
    assert species.reac_ts_done[0] == 0
    assert species.reac_obj[1].association_covered
    assert species.reac_ts_done[1] == -998


@pytest.mark.parametrize('settings', [
    dict(bimol=0, bimol_families=['barrierless']),
    dict(bimol=1, bimol_families=['abstraction']),
    dict(bimol=1, bimol_families=['all'], skip_families=['barrierless']),
])
def test_unselected_association_does_not_modify_or_submit(settings):
    species = SimpleNamespace()
    qc = Mock()
    bimol_association.prepare(species, settings, qc)
    assert vars(species) == {}
    assert not qc.mock_calls
