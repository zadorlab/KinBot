"""H₂-loss thresholds and competition with saddles connecting the same fragments."""

import copy
import itertools
import json
import shutil
import subprocess
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import pytest

from kinbot import pes
from kinbot.mess import MESS
from kinbot.parameters import Parameters
from kinbot.reaction_path import (compare_pathways, reaction_path_id,
                                  read_summary_paths, summary_path_line)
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


def declared_reaction(family):
    parent, reactions = complex_output.TestComplexMESS().reactions(True)
    reaction = reactions[0]
    reaction.instance_name = f'{routing_key(parent)}_{family}_2_3'
    parent.reac_type = [family]
    parent.reac_inst = [[1, 0, 2]]
    parent.reac_name = [reaction.instance_name]
    return parent, reaction


@pytest.mark.parametrize('family', ['hom_sci', 'h2_elim_barrierless'])
def test_declared_exit_summary_does_not_require_saddle_metadata(family):
    name = f'parent_{family}_2_3'
    reaction = SimpleNamespace(instance_name=name, ts=SimpleNamespace())
    assert reaction_path_id(reaction) is None
    assert summary_path_line(reaction) is None
    assert read_summary_paths([f'SUCCESS 10.00 {name} residue H2']) == {}
    assert compare_pathways(name, None, 10., 'actual_saddle', 'ordinary', 15.) == (
        'replace' if family == 'hom_sci' else 'distinct')
    assert compare_pathways('actual_saddle', 'ordinary', 15., name, None, 10.) == (
        'keep' if family == 'hom_sci' else 'distinct')


@pytest.mark.parametrize('family', ['hom_sci', 'h2_elim_barrierless'])
def test_pes_retains_actual_saddle_classes_instead_of_declared_exit(family):
    rows = [['R', f'parent_{family}_2_3', ['P', 'H2'], 0.],
            ['R', 'saddle_a', ['P', 'H2'], 20.],
            ['R', 'saddle_b', ['P', 'H2'], 25.]]
    paths = {'saddle_a': 'path_a', 'saddle_b': 'path_b'}
    for order in itertools.permutations(rows):
        selected = []
        for row in order:
            pes.select_summary_reaction(selected, row, paths)
        expected = {'saddle_a', 'saddle_b'}
        if family == 'h2_elim_barrierless':
            expected.add(rows[0][1])
        assert {row[1] for row in selected} == expected


@pytest.mark.parametrize('family', ['hom_sci', 'h2_elim_barrierless'])
@pytest.mark.parametrize('mc', [0, 1])
def test_declared_exit_mess_uses_products_without_counting_a_placeholder_ts(
        output_directory, family, mc):
    parent, reaction = declared_reaction(family)
    writer = MESS(dict(output_directory, multi_conf_tst=mc), parent)
    original = writer._parent_symmetry

    def check_parent(point, **kwargs):
        assert point is not reaction.ts
        return original(point, **kwargs)

    with patch.object(writer, '_parent_symmetry', side_effect=check_parent), \
         patch.object(writer, 'write_barrier', side_effect=AssertionError('placeholder saddle')):
        writer.write_input(None)
    text = Path('me/mess_0000.inp').read_text()
    assert text.count('Core PhaseSpaceTheory') == 1
    assert 'Tunneling' not in text
    assert '{blessname}' not in text
    potential = {fields[0]: float(fields[1]) for line in text.splitlines()
                 if (fields := line.split()) and fields[0].startswith('Potential')}
    assert potential['PotentialPrefactor[au]'] == .6
    assert potential['PotentialPowerExponent'] == 6.


@pytest.mark.skipif(shutil.which('mess') is None, reason='Public MESS is not installed')
def test_declared_h2_exit_is_accepted_by_public_mess(output_directory):
    parent, _ = declared_reaction('h2_elim_barrierless')
    MESS(output_directory, parent).write_input(None)
    result = subprocess.run([shutil.which('mess'), 'mess_0000.inp'], cwd='me',
                            capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stdout + result.stderr
    assert Path('me/mess_0000.out').stat().st_size > 0


@pytest.mark.parametrize('family', ['hom_sci', 'h2_elim_barrierless'])
def test_calculated_stereochemical_saddles_supersede_declared_exit_in_any_order(
        output_directory, tmp_path, monkeypatch, family):
    parent, saddles = complex_output.TestComplexMESS().reactions()
    for reaction in saddles:
        reaction.do_vdW = False
        reaction.ts.stereopath_id = reaction.instance_name
        reaction.ts.stereopath_metadata.update(id=reaction.instance_name, broken_bonds=[[0, 1], [0, 2]],
                                              formed_bonds=[[1, 2]])
    declared = copy.copy(saddles[0])
    declared.instance_name = f'parent_{family}_2_3'
    declared.ts = copy.deepcopy(parent)
    for index, order in enumerate(itertools.permutations([declared, *saddles])):
        directory = tmp_path / str(index)
        directory.mkdir()
        (directory / 'me').mkdir()
        monkeypatch.chdir(directory)
        parent.reac_inst = [[1, 0, 2] for reaction in order]
        parent.reac_obj = list(order)
        parent.reac_ts_done = [-1] * len(order)
        parent.reac_type = [family if reaction is declared else 'test' for reaction in order]
        MESS(output_directory, parent).write_input(None)
        text = Path('me/mess_0000.inp').read_text()
        assert 'Union ! 2 stereochemical pathways' in text
        assert 'Core PhaseSpaceTheory' not in text


def test_h2_site_matching_uses_irc_bonds_and_preserves_other_sites(output_directory):
    from kinbot import postprocess
    from kinbot.reaction_path import h2_loss_channels, h2_site_labels, redundant_h2_exits
    from kinbot.species_routing import routing_name
    from kinbot.stereo_identity import require_supported_identity

    # Atom indices for ethane: C0 has H2/H3/H4 and C1 has H5/H6/H7.
    # Both candidate fragment sets represent ethene cation + H2, after relaxation.
    parent = complex_output.species('C2H6')
    ethene = complex_output.species('C2H4')
    for point in (parent, ethene):
        point.charge, point.mult = 1, 2
        point.characterize()
    products = [ethene, complex_output.species('H2')]
    prefix = routing_name(parent)

    def route(family, suffix, broken=(), formed=()):
        ts = copy.copy(parent)
        name = f'{prefix}_{family}_{suffix}'
        if family != 'h2_elim_barrierless':
            ts.optical_reference = require_supported_identity(parent)
            ts.wellorts = 1
            ts.stereopath_id = 'ordinary'
            ts.stereopath_metadata = dict(schema='kinbot.stereopath.v1', id='ordinary',
                                          broken_bonds=broken, formed_bonds=formed)
        return SimpleNamespace(instance_name=name, ts=ts, products=products, do_vdW=False,
                               prod_opt=[SimpleNamespace(species=p) for p in products])

    first = route('h2_elim_barrierless', '3_4')
    second = route('h2_elim_barrierless', '6_7')
    # The atom numbers in the search name describe the guess; the IRC moved H2/H3.
    geminal = route('h2_elim', '6_7', [[3, 0], [0, 2]], [[3, 2]])
    vicinal = route('h2_elim', '3_6', [[0, 2], [1, 5]], [[2, 5]])
    for order in ((first, second, geminal, vicinal), (vicinal, geminal, second, first)):
        parent.reac_obj = list(order)
        parent.reac_inst = [[2, 0, 3] if r is first else [5, 1, 6] for r in order]
        parent.reac_name = [r.instance_name for r in order]
        parent.reac_type = ['h2_elim_barrierless' if r in (first, second) else 'h2_elim'
                            for r in order]
        parent.reac_ts_done = [-1] * len(order)
        assert redundant_h2_exits(parent) == {first.instance_name}
        postprocess.create_summary_file(parent, None, output_directory)
        records = Path(f'summary_{prefix}.out').read_text().splitlines()
        labels = h2_site_labels(parent, h2_loss_channels(parent))
        assert [s.split()[2:] for s in records if s.startswith('# kinbot_h2_saddles ')] == [
            [first.instance_name, labels[first.instance_name], geminal.instance_name]]
        assert sum(s.startswith('SUCCESS') for s in records) == 4
        postprocess.createPESViewerInput(parent, None, output_directory)
        plot = Path('pesviewer.inp').read_text()
        assert second.instance_name in plot and first.instance_name not in plot
        # An unsuccessful matching search cannot supersede either estimate.
        parent.reac_ts_done[order.index(geminal)] = -999
        assert len(redundant_h2_exits(parent)) == 1
        assert min(first.instance_name, second.instance_name) not in redundant_h2_exits(parent)
        # Even if a separate scission search supplies the same fragments,
        # PESViewer should show a single direct PST connection.
        parent.reac_ts_done[order.index(vicinal)] = -999
        hom = route('hom_sci', '1_2')
        parent.reac_obj.append(hom)
        parent.reac_inst.append([0, 1])
        parent.reac_type.append('hom_sci')
        parent.reac_name.append(hom.instance_name)
        parent.reac_ts_done.append(-1)
        postprocess.createPESViewerInput(parent, None, output_directory)
        plot = Path('pesviewer.inp').read_text()
        assert hom.instance_name not in plot
        assert min(first.instance_name, second.instance_name) in plot


@pytest.mark.parametrize('task', ['lowestpath', 'allpaths'])
def test_filtered_pes_keeps_unmatched_h2_loss_alongside_saddle(task):
    well, products = ['R'], ['H2_P']
    pst = ['R', 'R_h2_elim_barrierless_3_4', ['H2', 'P'], 11.]
    saddle = ['R', 'R_h2_elim_3_6', ['H2', 'P'], 25.]
    for rows in ([pst, saddle], [saddle, pst]):
        conn, bars = pes.get_connectivity(well, products, rows)
        _, _, chosen, _ = pes.filter_stat_points({}, well, products, rows, conn, bars,
                                                 {}, task, ['R', 'H2_P'], {saddle[1]: 'ordinary'})
        assert {r[1] for r in chosen} == {pst[1], saddle[1]}


@pytest.mark.parametrize('omit', [None, 'geminal', 'pst', 'unfinished'])
def test_pes_can_exclude_the_matching_h2_saddle(output_directory, monkeypatch, omit):
    import logging

    parent, products = '100', ['200', '300']
    pst, geminal, vicinal = (f'{parent}_{name}' for name in
                             ('h2_elim_barrierless_3_4', 'h2_elim_3_4', 'h2_elim_3_6'))
    lines = [f'# kinbot_h2_saddles {pst} example_site {geminal}']
    for name in (geminal, vicinal):
        lines.append('# kinbot_stereopath ' + json.dumps(
            dict(schema='kinbot.stereopath.v1', id='ordinary', reaction=name)))
    lines += [f'SUCCESS 1.0 {name} 200 300' for name in (pst, geminal, vicinal)
              if name != geminal or omit != 'unfinished']
    Path(parent).mkdir()
    Path(parent, f'summary_{parent}.out').write_text('\n' * 5 + '\n'.join(lines) + '\n')
    values = {parent: -10., '200': -5., '300': -4.97, geminal: -9.9, vicinal: -9.93}

    def get_energy(wells, job, *args, **kwargs):
        value = (values[job], 0.)
        return (*value, (0, -1)) if kwargs.get('with_l3') else value

    found = []
    def collect(par, wells, product_names, saddles, barrierless, *args):
        found.extend(r[1] for r in [*saddles, *barrierless])

    monkeypatch.setattr(pes, 'logger', logging.getLogger('KinBot'), raising=False)
    for method in ('ensure_current_run', 'validate_theory_restart', 'copy_from_kinbot',
                   'create_rotdpy_inputs'):
        monkeypatch.setattr(pes, method, lambda *args: None)
    monkeypatch.setattr(pes, 'get_energy', get_energy)
    monkeypatch.setattr(pes, 'get_zpe', lambda *args: 0.)
    monkeypatch.setattr(pes, 'get_l3energy', lambda *args: (0, -1))
    monkeypatch.setattr(pes, 'create_pesviewer_input', collect)
    par = dict(output_directory, L3_calc=0, single_point_qc='orca',
               skip_reactions={'geminal': [geminal], 'pst': [pst]}.get(omit, []))
    pes.postprocess(par, [parent], 'all', [], 30.)
    assert set(found) == ({pst, vicinal} if omit in ('geminal', 'unfinished') else {geminal, vicinal})
