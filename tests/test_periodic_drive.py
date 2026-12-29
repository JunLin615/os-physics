import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class PeriodicDrive(unittest.TestCase):
    def setUp(self):
        self.case = json.loads(Path("examples/periodic_drive.json").read_text())

    def test_delayed_nyquist_and_dc(self):
        del self.case["springs"]
        history = solve(self.case)["history"]
        t = np.array(history["times_s"])
        near = 1 + np.cos(20*np.pi*t) + np.cos(40*np.pi*t)
        phase = 20*np.pi*(t-.0125)
        far = .5 - np.sin(phase) + .5*np.cos(2*phase)
        z = np.array(history["displacement_m"])[:, :, 2]
        np.testing.assert_allclose(z*1e6, np.column_stack((near, far)), atol=1e-14)
        quarter, cycle = history["exposures"]
        self.assertAlmostEqual(quarter["difference_m"]*1e6, .5+1/np.pi)
        self.assertAlmostEqual(cycle["difference_m"]*1e6, .5)

    def test_odd_history_with_spring_reactions(self):
        data = self.case["periodic"]
        t = np.arange(5)*.02
        x = np.zeros((5, 9))
        x[:, 2] = 1e-6*np.cos(20*np.pi*t)
        x[:, 5] = 2e-6*np.sin(40*np.pi*t)
        data.update(dt_s=.02, support_m=x.tolist())
        history = solve(self.case)["history"]
        # Forces on the structure from each moving spring at the sampled instants.
        x[:, 5] = 2e-6*np.sin(40*np.pi*(t-.0125))
        z = np.array(history["displacement_m"])[:, :, 2]
        force = np.array(history["reaction_N"])[:, [2, 5]]
        np.testing.assert_allclose(force, 5e5*(x[:, [2, 5]]-z), atol=1e-13)
        velocity = np.column_stack((-20*np.pi*1e-6*np.sin(20*np.pi*t),
                                    40*np.pi*2e-6*np.cos(40*np.pi*(t-.0125))))
        mean = np.mean((force*velocity).sum(axis=1))
        self.assertGreater(mean, 0)
        for key in ("mean_input_W", "mean_damping_W"):
            self.assertAlmostEqual(history[key], mean, 16)

    def test_bad_history(self):
        for update in (dict(drive_Hz=[1]), dict(periodic=dict(dt_s=0, support_m=[[1],[2]])),
                       dict(periodic=dict(dt_s=.1, support_m=[[1],[2]]))):
            with self.assertRaises(ValueError):
                solve(dict(self.case, **update))
