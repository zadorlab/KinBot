"""Bound the force search without declaring a particular product in advance."""
from pathlib import Path
from unittest.mock import Mock

import numpy as np
import pytest
from ase import Atoms
from ase.calculators.calculator import Calculator, all_changes

from kinbot import bimol


class ZeroCalculator(Calculator):
    implemented_properties = ['energy', 'forces']

    def calculate(self, atoms=None, properties=('energy', 'forces'), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        self.results = dict(energy=0., forces=np.zeros((len(atoms), 3)))


def pair(distance=3.92, symbols='CO'):
    atoms = Atoms(symbols, positions=[[0., 0., 0.], [distance, 0., 0.]])
    atoms.info.update(charge=0, spin=1)
    return atoms


@pytest.mark.parametrize('symbols,distance', [('CO', 1.57), ('CC', 1.67),
    ('OH', 1.12), ('CH', 1.22), ('HH', .77)])
def test_compact_new_contacts_cover_hydrogen_and_heavy_atoms(symbols, distance):
    original = pair(symbols=symbols)
    assert bimol._progress_milestone(pair(distance+.01, symbols), original) is None
    milestone = bimol._progress_milestone(pair(distance, symbols), original)
    assert milestone['kind'] == 'formed'


def test_low_force_contact_does_not_become_an_original_bond(tmp_path):
    trial = bimol._trial(pair(1.90), .1, [[0, 1]], [], ZeroCalculator(),
        dict(bimol.DEFAULTS, path_steps=1), tmp_path, reference=pair())
    assert trial['first_change'] == 0
    assert trial['milestone'] is None
    assert trial['record']['state'] == 'changed'
    assert all(not frame.constraints for frame in trial['frames'])


def test_any_bond_can_trigger_progress_not_only_the_requested_pair():
    original = Atoms('COH', positions=[[0, 0, 0], [4, 0, 0], [0, 0, 4]])
    changed = original.copy()
    changed.positions[2] = [.99, 0, 0]
    assert bimol._progress_milestone(changed, original)['bond'] == [0, 2]
    original = pair(1.4)
    assert bimol._progress_milestone(pair(2.1), original)['kind'] == 'broken'


def fake_trial(calls, distances, energies):
    def trial(start, force, formed, broken, calculator, settings, directory,
              reference=None, continuation=None):
        calls.append(dict(start=start.copy(), reference=reference.copy(), force=force,
                          continuation=continuation, steps=settings['path_steps']))
        ds = [start.get_distance(0, 1), 1.42] if continuation else distances
        es = [0., -.1] if continuation else energies
        frames = [pair(d) for d in ds]
        for frame, energy in zip(frames, es):
            frame.info['energy'] = energy
        milestone = {'kind': 'formed', 'bond': [0, 1], 'distance': ds[-1]}
        return dict(force=force, atoms=frames[-1].copy(), frames=frames,
                    milestone=milestone, first_change=0, record={'force': force})
    return trial


@pytest.mark.parametrize('outcome', ['different', 'reactants', 'unconverged', 'error'])
def test_one_probe_after_all_bisections_and_at_most_one_continuation(tmp_path, monkeypatch, outcome):
    calls = []
    monkeypatch.setattr(bimol, '_trial', fake_trial(calls,
        [3.92, 2.5, 2., 1.9, 1.6, 1.57], [0., -.1, .2, .4, .6, .5]))
    identity = lambda atoms: dict(status='assigned', id='reactants')
    monkeypatch.setattr(bimol, '_endpoint_configuration', identity)
    def probe(atoms, calculator, settings, expected, directory):
        assert not atoms.constraints
        assert settings['endpoint_steps'] == 50
        # A minimum check must never replace the geometry being forced.
        atoms.positions[1, 0] = 8.
        if outcome == 'error':
            raise RuntimeError('minimum check failed')
        return dict(converged=outcome != 'unconverged',
            configured_identity=dict(status='assigned',
                id='other' if outcome == 'different' else 'reactants')), atoms
    check = Mock(side_effect=probe)
    monkeypatch.setattr(bimol, '_endpoint', check)
    candidates, metadata = bimol._force_path(pair(), [[0, 1]], [], None,
        dict(bimol.DEFAULTS, path_steps=200), tmp_path)
    assert check.call_count == 1
    assert candidates
    assert len(candidates) <= 4
    continued = [c for c in calls if c['continuation']]
    assert len(continued) == (outcome != 'different')
    if continued:
        assert continued[0]['start'].get_distance(0, 1) == pytest.approx(1.57)
        assert continued[0]['continuation']['distance'] == pytest.approx(1.42)
        assert continued[0]['steps'] == 80
    assert all(c['force'] <= bimol.DEFAULTS['force_max'] for c in calls)
    assert all(c['reference'].get_distance(0, 1) == pytest.approx(3.92) for c in calls)
    assert len(calls) == 1 + bimol.DEFAULTS['force_bisections'] + bool(continued)
    # The first ordinary contact is kept, including when a continuation starts
    # from a geometry that already contains the new bond.
    anchor = next(c for c in candidates if c['source'] == 'pre_connectivity')
    assert anchor['atoms'].get_distance(0, 1) == pytest.approx(2.)
    assert candidates[0] is anchor


def test_connectivity_guess_precedes_maxima_below_separated_reactants(tmp_path, monkeypatch):
    # The approach and the local maxima are all below the separated-reactant
    # reference (zero). Their energy ordering must not displace the bond change.
    monkeypatch.setattr(bimol, '_trial', fake_trial([],
        [3.92, 3.5, 3., 2.5, 2., 1.9, 1.6, 1.57],
        [-1., -.7, -.8, -.9, -.8, -.7, -.6, -.7]))
    monkeypatch.setattr(bimol, '_endpoint_configuration', lambda atoms: dict(status='assigned', id='input'))
    monkeypatch.setattr(bimol, '_endpoint', lambda *args: (
        dict(converged=True, configured_identity=dict(status='assigned', id='other')), None))
    candidates, _ = bimol._force_path(pair(), [[0, 1]], [], None,
        dict(bimol.DEFAULTS, force_levels=2, force_bisections=0), tmp_path)
    assert candidates[0]['source'] == 'pre_connectivity'
    assert candidates[0]['atoms'].get_distance(0, 1) == pytest.approx(2.)
    assert any(c['source'] == 'energy_maximum' for c in candidates[1:])


def test_late_peak_is_not_displaced_by_earlier_reorientation_peaks(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(bimol, '_trial', fake_trial(calls,
        [3.92, 3.5, 3.3, 3.1, 3., 2.8, 2.6, 2., 1.95, 1.6, 1.57],
        [0., .1, 0., .2, 0., .3, 0., .2, .3, 1., .9]))
    monkeypatch.setattr(bimol, '_endpoint_configuration', lambda atoms: dict(status='assigned', id='input'))
    monkeypatch.setattr(bimol, '_endpoint', lambda *args: (
        dict(converged=True, configured_identity=dict(status='assigned', id='other')), None))
    candidates, _ = bimol._force_path(pair(), [[0, 1]], [], None,
        dict(bimol.DEFAULTS, force_levels=2, force_bisections=0), tmp_path)
    assert any(c['source'] == 'energy_maximum'
        and c['atoms'].get_distance(0, 1) == pytest.approx(1.6) for c in candidates)
    assert len(candidates) <= 4


def test_no_milestone_still_supplies_energy_maximum_guesses(tmp_path, monkeypatch):
    trial = fake_trial([], [3.92, 3., 2.5], [0., 1., 0.])
    def no_milestone(*args, **kwargs):
        result = trial(*args, **kwargs)
        result['milestone'] = None
        return result
    monkeypatch.setattr(bimol, '_trial', no_milestone)
    check = Mock(side_effect=AssertionError('no minimum check without milestone'))
    monkeypatch.setattr(bimol, '_endpoint', check)
    candidates, metadata = bimol._force_path(pair(), [[0, 1]], [], None,
        dict(bimol.DEFAULTS, force_levels=2), tmp_path)
    assert any(c['source'] == 'energy_maximum' for c in candidates)
    assert metadata['minimum_check'] is None
    check.assert_not_called()


class LateAddition(Calculator):
    """Two minima at 1.40/3.92 Å, separated by a saddle at 1.60 Å."""
    implemented_properties = ['energy', 'forces']
    derivative = np.poly1d(np.poly([1.4, 1.6, 3.92]))
    potential = np.polyint(derivative)

    def calculate(self, atoms=None, properties=('energy', 'forces'), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        vector = atoms.positions[1] - atoms.positions[0]
        distance = np.linalg.norm(vector)
        force = self.derivative(distance) * vector / distance
        self.results = dict(energy=float(self.potential(distance)), forces=np.array([force, -force]))


def test_real_force_and_sella_search_recover_a_saddle_inside_the_old_cutoff(tmp_path):
    settings = dict(bimol.DEFAULTS, sella_fmax=.0001, sella_steps=100)
    candidates, metadata = bimol._force_path(pair(), [[0, 1]], [],
        LateAddition(), settings, tmp_path/'force')
    assert metadata['minimum_check']['different_minimum']
    assert len(list((tmp_path/'force').glob('minimum_check/result.json'))) == 1
    candidate = candidates[0]
    assert candidate['source'] == 'pre_connectivity'
    assert any(c['source'] == 'energy_maximum'
               and c['atoms'].get_distance(0, 1) < 1.96 for c in candidates)
    result, ts = bimol._refine_candidate(candidate, 0, 1, LateAddition(),
        settings, tmp_path/'refine')
    assert result['converged'] and result['saddle'] and result['sella_order'] == 1
    assert ts.get_distance(0, 1) == pytest.approx(1.6, abs=.002)


class HydrogenTransfer(Calculator):
    """A curved two-distance surface for CH + H -> C + H2."""
    implemented_properties = ['energy', 'forces']
    reactant = (1.09 - 3.12) / 2
    product = (3.12 - .74) / 2
    saddle = .185
    length = np.poly1d(np.polyfit([reactant, saddle, product], [4.21, 2.2, 3.86], 2))
    slope = np.polyder(length)
    derivative = np.poly1d(np.poly([reactant, saddle, product]) * .4)
    potential = np.polyint(derivative)

    def calculate(self, atoms=None, properties=('energy', 'forces'), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        first = atoms.positions[1] - atoms.positions[0]
        second = atoms.positions[2] - atoms.positions[1]
        r1, r2 = np.linalg.norm(first), np.linalg.norm(second)
        coordinate = (r1 - r2) / 2
        delta = r1 + r2 - self.length(coordinate)
        ds = self.derivative(coordinate) - 2 * delta * self.slope(coordinate)
        dlength = 2 * delta
        u1, u2 = first / r1, second / r2
        cosine = np.dot(u1, u2)
        g1 = (.5 * ds + dlength) * u1 - .2 * (u2 - cosine * u1) / r1
        g2 = (-.5 * ds + dlength) * u2 - .2 * (u1 - cosine * u2) / r2
        self.results = dict(energy=float(self.potential(coordinate) + delta**2 + .2*(1-cosine)),
                            forces=np.array([g1, -g1+g2, -g2]))


@pytest.mark.parametrize('axis', [[1., 0., 0.], [-.22909416, -.93678983, .26446300]])
def test_real_hydrogen_transfer_reaches_h2_and_recovers_the_saddle(tmp_path, axis):
    # Rotating a linear molecule must preserve both degenerate bending modes.
    line = np.asarray(axis) / np.linalg.norm(axis)
    atoms = Atoms('CHH', positions=np.outer([0., 1.09, 4.21], line))
    atoms.info.update(charge=0, spin=3)
    settings = dict(bimol.DEFAULTS, sella_fmax=.001, sella_steps=100)
    candidates, metadata = bimol._force_path(atoms, [[2, 1]], [[1, 0]],
        HydrogenTransfer(), settings, tmp_path/'force')
    assert metadata['minimum_check']['different_minimum']
    assert metadata['minimum_check']['distances']['formed'][0] < .8
    assert metadata['minimum_check']['distances']['broken'][0] > 2.
    candidate = candidates[0]
    assert candidate['source'] == 'pre_connectivity'
    result, ts = bimol._refine_candidate(candidate, 0, 3, HydrogenTransfer(),
        settings, tmp_path/'refine')
    assert result['converged'] and result['saddle'] and result['sella_order'] == 1
    assert ts.get_distance(0, 1) == pytest.approx(1.285, abs=.01)
    assert ts.get_distance(1, 2) == pytest.approx(.915, abs=.01)
