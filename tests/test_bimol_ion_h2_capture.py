"""Both MESS writers use the ion--H2 potential and Langevin normalization."""
import copy
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from kinbot import constants
from kinbot.bimol_mess import RecordRenderer
from kinbot.bimol_network import _species_data
from tests.test_bimol_mess import ABSTRACTION, parameters, rates
from tests.test_ion_h2_pst import ion_h2_system, langevin_rate


@pytest.mark.parametrize('charge', [-1, 1, 2])
@pytest.mark.parametrize('mc', [False, True])
@pytest.mark.skipif(shutil.which(ABSTRACTION) is None, reason='MESS abstraction program is not installed')
def test_bimolecular_ion_h2_capture_matches_langevin(tmp_path, charge, mc):
    parent, reaction = ion_h2_system(charge)
    fragments = [_species_data(point) for point in reaction.products]
    writer = RecordRenderer(parameters(tmp_path), None)
    if mc:
        original = copy.deepcopy(writer.members(fragments[0])[0])
        second = dict(original, zero_energy_hartree=
                      original['zero_energy_hartree'] + .5/constants.AUtoKCAL)
        fragments[0]['thermochemistry'].update(conformer_representation='MC-RRHO',
            hir={'rotors': []}, conformer_inventory=[
                dict(record, retained=True, status='valid') for record in (original, second)])
    reference = sum(writer.ground(data) for data in fragments)
    text = ('TemperatureList[K] 300 500 1000\nAtomDistanceMin[angstrom] 0.5\n'
            'RateOutput capture.out\nLogOutput capture.log\n')
    text += ''.join(writer.bimolecular(dict(id=name, fragment_data=fragments), reference)
                    for name in ('R', 'P'))
    text += 'Barrier capture\n' + writer.pst(fragments, reference, parent.mult)
    assert f'PotentialPrefactor[au] {2.7185*charge**2:.12g}' in text
    assert 'PotentialPowerExponent 4.' in text
    (tmp_path/'capture.inp').write_text(text)
    run = subprocess.run([writer.par['mess_abstraction_command'], 'capture.inp'], cwd=tmp_path,
                         capture_output=True, text=True, timeout=30)
    assert run.returncode == 0, run.stdout+run.stderr
    coefficients = rates(Path(tmp_path/'capture.out'))[:, 1:]
    np.testing.assert_allclose(coefficients, langevin_rate(reaction.products), rtol=.005)
