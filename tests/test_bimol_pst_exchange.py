"""Compare MESS capture state counts for specified fragment pairs."""
from copy import deepcopy
import re
import shutil
import subprocess

import numpy as np
import pytest

from kinbot import frequencies
from kinbot.bimol_mess import BimolecularMESS, RecordRenderer
from kinbot.bimol_network import _species_data
from kinbot.mess import MESS
from tests.test_bimol_mess import ABSTRACTION, methanol_records, parameters, rates
from tests.test_complex_mess import species


def symmetry_factor(block):
    return float(re.search(r'SymmetryFactor\s+(\S+)', block).group(1))


@pytest.mark.parametrize('other, divisor', [('CH3', 72), ('H', 6)])
def test_event_rate_for_methyl_capture(tmp_path, other, divisor):
    fragments = [species('CH3', 2), species(other, 2)]
    data = [_species_data(p) for p in fragments]
    par = parameters(tmp_path)
    molecular = MESS(par, species('C2H6' if other == 'CH3' else 'CH4'))
    bimol = RecordRenderer(par, None)
    reference = sum(bimol.ground(fragment) for fragment in data)
    blocks = [molecular._phase_space_models(fragments, 'C2H6' if other == 'CH3' else 'C1H4', 0., 0., 1., 1.),
              bimol.pst(data, reference, 1)]
    assert [symmetry_factor(block) for block in blocks] == [divisor, divisor]
    if not shutil.which(ABSTRACTION):
        pytest.skip('MESS abstraction executable required for rate comparison')
    header = ('TemperatureList[K] 300 500 1000\nAtomDistanceMin[angstrom] 0.5\n'
              'RateOutput capture.out\nLogOutput capture.log\n')
    for name in ('R', 'P'):
        header += bimol.bimolecular(dict(id=name, fragment_data=data), reference)
    coefficients = []
    for block in blocks:
        (tmp_path/'capture.inp').write_text(header + 'Barrier capture\n' + block)
        subprocess.run([par['mess_abstraction_command'], 'capture.inp'], cwd=tmp_path, check=True,
                       capture_output=True, timeout=30)
        coefficients.append(rates(tmp_path/'capture.out')[:, 1])
    assert coefficients[1] == pytest.approx(coefficients[0], rel=.005)
    if other == 'CH3':
        assert coefficients[1][0] == pytest.approx(1.48019e-11, rel=.005)


def test_capture_retains_a_bend_smaller_than_the_print_precision(tmp_path):
    bent, partner = species('CO2'), species('H2')
    bent.geom[0, 0] += 3.e-7
    par = parameters(tmp_path)
    fragments = [bent, partner]
    with np.errstate(divide='raise'):
        blocks = [MESS(par, species('CH4'))._phase_space_models(fragments, 'C1H2O2', 0., 0., 1., 1.),
                  RecordRenderer(par, None).pst([_species_data(p) for p in fragments], 0., 1)]
    expected = frequencies.rotational_constants(bent.geom, bent.atom)
    expected += [frequencies.rotational_constants(partner.geom, partner.atom)[1]] * 2
    for block in blocks:
        line = next(s for s in block.splitlines() if 'RotationalConstants' in s)
        values = [float(x) for x in line.split()[1:]]
        assert np.all(np.isfinite(values))
        assert values == pytest.approx(expected)


@pytest.mark.parametrize('changed', ['isotope', 'charge', 'spin', 'configuration'])
def test_different_fragments_do_not_receive_exchange_divisor(tmp_path, changed):
    if changed == 'configuration':
        from kinbot.stationary_pt import StationaryPoint
        from kinbot import symmetry
        first = StationaryPoint('butanol', 0, 1, smiles='C[C@H](O)CC')
        first.characterize()
        symmetry.calculate_symmetry(first)
        first.energy, first.zpe = -1., .01
        first.freq = first.reduced_freqs = [500.] * (3 * first.natom - 6)
    else:
        first = species('CH3', 2)
    second = deepcopy(first)
    if changed == 'configuration':
        second.geom = second.geom * [-1., 1., 1.]
    elif changed == 'isotope':
        second.isotopes = [13 if a == 'C' else 0 for a in second.atom]
    elif changed == 'charge':
        second.charge, second.mult = 1, 1
    else:
        second.mult = 4
    # Hold the individual rotational and optical counts fixed to isolate exchange.
    points = [first, second]
    data = [_species_data(p) for p in points]
    writer = RecordRenderer(parameters(tmp_path), first)
    for point, record in zip(points, data):
        point.sigma_ext = record['thermochemistry']['sigma_ext'] = 1
        record['thermochemistry']['optical_counting']['remaining_multiplier'] = 1
    assert symmetry_factor(writer.pst(data, 0., 1)) == 1
    assert symmetry_factor(writer._phase_space_models(points, 'pair', 0., 0., 1., 1.)) == 1


def test_ethyl_disproportionation_saddle_is_written_for_identical_reactants(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    # Supply analytic frequencies and energies for C2H5 + C2H5 -> C2H6 + C2H4.
    ethyl = _species_data(species('C2H5', 2))
    products = [_species_data(species(formula)) for formula in ('C2H6', 'C2H4')]
    saddle = species('trans-butane')
    saddle.energy = 2 * ethyl['energy'] + .04
    saddle.freq[0] = -750.
    saddle = _species_data(saddle)
    records = methanol_records(hir=False)
    path = records['rate_models']['pathways'][0]
    records['rate_models']['pathways'] = [path]
    records['nodes'] = [node for node in records['nodes'] if node['id'] in (path['reactant'], path['product'])]
    for node in records['nodes']:
        node['fragment_data'] = [ethyl, ethyl] if node['id'] == path['reactant'] else products
    path.update(stationary_point=saddle, reactant_complex=None, product_complex=None)
    writer = BimolecularMESS(parameters(tmp_path), records)
    writer.write_input()
    assert not writer.warnings
    assert len(writer.mess_jobs) == 1
    text = (tmp_path/'me'/(writer.mess_jobs[0]['stem']+'.inp')).read_text()
    barrier = text.split('Barrier abstraction\n')[1]
    assert symmetry_factor(barrier) == symmetry_factor(writer.rrho(saddle, writer.reference,
                                                                   depths=writer._depths(path)))


def test_older_fragment_records_without_configurations(tmp_path):
    fragments = [_species_data(species(formula, 2)) for formula in ('CH3', 'H')]
    for fragment in fragments:
        del fragment['stereochemical_identity']
    writer = RecordRenderer(parameters(tmp_path), None)
    assert symmetry_factor(writer.pst(fragments, 0., 1)) == 6
    # Older records do not contain the isotope labels or resonance ensemble
    # needed to reconstruct the configured identity from coordinates alone.
    with pytest.raises(ValueError, match='Regenerate the bimolecular network'):
        writer.pst([fragments[0], fragments[0]], 0., 1)
    with pytest.raises(ValueError, match='Regenerate the bimolecular network'):
        BimolecularMESS._identity_pair(dict(id='reactants', kind='bimolecular', fragment_data=fragments))
