import json
from pathlib import Path
import unittest

import numpy as np
from os_physics.base_response import history, sparse_history


class Newmark(unittest.TestCase):
    def setUp(self):
        self.data = json.loads((Path(__file__).resolve().parents[1]/"studies/base_pulse.json").read_text())

    def test_refinement(self):
        errors = []
        for n in (16, 32, 64):
            self.data.update(times_s=np.linspace(0, .03125, n+1).tolist(),
                             base_m_s2=[[.2, .3, 1]]*(n+1))
            result = sparse_history(**self.data, observe=[3, 0])
            exact = history(**self.data)
            errors.append(np.max(abs(np.array(exact["relative_m"])[:,[3,0]] - result["relative_m"])))
            self.assertEqual(result["step_factorizations"], 1)
            np.testing.assert_allclose(np.array(result["absolute_accel_m_s2"])[:,1],
                                       self.data["base_m_s2"])
            self.assertLess(max(abs(np.array(result["imbalance_J"]))), 1e-15)
            self.assertTrue(np.all(np.diff(result["dissipated_J"]) >= 0))
        np.testing.assert_allclose(np.array(errors[:-1])/errors[1:], 4, rtol=.04)

    def test_pulse(self):
        self.data.update(stiffness_s=0, mass_per_s=0)
        result = sparse_history(**self.data, observe=[3])
        energy = np.array(result["relative_kinetic_J"]) + result["strain_J"]
        self.assertGreater(energy[2], 0)
        np.testing.assert_allclose(energy[2:], energy[2], atol=0, rtol=1e-12)
        self.assertLess(max(result["max_residual_N"]), 1e-12)
        with self.assertRaises(ValueError):
            sparse_history(**self.data, observe=[3,3])
