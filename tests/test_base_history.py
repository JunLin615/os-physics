import json
from pathlib import Path
import subprocess
import sys
import unittest

import numpy as np

from os_physics.base_response import history

CASE = Path(__file__).resolve().parents[1] / "studies/base_pulse.json"


class BaseHistory(unittest.TestCase):
    def setUp(self):
        self.data = json.loads(CASE.read_text())

    def test_linear_ramp(self):
        t = np.array(self.data["times_s"])
        self.data.update(base_m_s2=[[0,0,time] for time in t], mass_per_s=0, stiffness_s=0)
        r = history(**self.data)
        w = np.sqrt(12000)
        expected = -2.5*(t-np.sin(w*t)/w)/w**2
        np.testing.assert_allclose(np.array(r["relative_m"])[:,3,2], expected)
        np.testing.assert_allclose(np.array(r["relative_velocity_m_s"])[:,3,2],
                                   -2.5*(1-np.cos(w*t))/w**2)
        np.testing.assert_allclose(np.array(r["absolute_accel_m_s2"])[:,3,2],
                                   t-2.5*np.sin(w*t)/w)
        np.testing.assert_allclose(np.array(r["absolute_accel_m_s2"])[:,0,2], t)

    def test_critical_step(self):
        t = np.array(self.data["times_s"])
        w = np.sqrt(12000)
        self.data.update(base_m_s2=[[0,0,1]]*len(t), mass_per_s=2*w, stiffness_s=0)
        r = history(**self.data)
        expected = -2.5*(1-(1+w*t)*np.exp(-w*t))/w**2
        np.testing.assert_allclose(np.array(r["relative_m"])[:,3,2], expected)

    def test_pulse(self):
        r = history(**self.data)
        energy = np.array(r["relative_kinetic_J"]) + r["strain_J"]
        self.assertTrue((np.diff(energy[2:]) < 0).all())
        run = subprocess.run([sys.executable, "-m", "os_physics.base_response", str(CASE)],
                             capture_output=True, text=True, check=True)
        self.assertEqual(json.loads(run.stdout), r)
        self.data.update(mass_per_s=0, stiffness_s=0)
        r = history(**self.data)
        energy = np.array(r["relative_kinetic_J"]) + r["strain_J"]
        np.testing.assert_allclose(energy[2:], energy[2], rtol=1e-11)
        np.testing.assert_allclose(history(**self.data, count=2)["relative_m"], 0, atol=1e-14)

    def test_rejections(self):
        for change in (dict(count=1), dict(base_m_s2=[[0,0,0]]), dict(times_s=[0,0]),
                       dict(times_s=[0,.1,.05]), dict(stiffness_s=-1)):
            with self.assertRaises(ValueError):
                history(**dict(self.data, **change))
