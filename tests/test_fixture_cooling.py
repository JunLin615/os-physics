import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.fixture_cooling import study
from benchmarks.fixture_feedback import _cool, _shoe_readout, study as feedback
from benchmarks.fixture_transfer import SIZE, BATH, basis, mesh


class ShoeTemperature(unittest.TestCase):
    def test_bilinear_and_empty(self):
        solid, thermal = (2, 2, 1), (4, 4, 2)
        nodes = np.array(mesh(thermal, SIZE, "bench")["nodes_m"])
        sites = mesh(solid, SIZE, "bench")["nodes_m"]
        transfer = basis(sites, thermal, "P1")
        points = SIZE*np.array([[.18, .88, 0], [.73, .43, 0], [1., 1., 0]])
        readout = _shoe_readout(points, solid, transfer)
        np.testing.assert_allclose(readout @ np.ones(len(nodes)), 1.)
        np.testing.assert_allclose(readout @ (nodes[:, 0]*nodes[:, 1]),
                                   points[:, 0]*points[:, 1])
        self.assertEqual(_shoe_readout(points[:0], solid, transfer).shape, (0, len(nodes)))

    def test_test_space_stays_thermal(self):
        # Two independent unit conductors from the top. Only the first
        # bottom node loses heat, sensing the second node's temperature.
        K = csr_matrix([[1., 0., -1.], [0., 1., -1.], [-1., -1., 2.]])
        H = csr_matrix([[1., 0., 0.]])
        G = csr_matrix([[0., 1., 0.]])
        temp = _cool(K, [2], H, np.array([.5]), readout=G)
        np.testing.assert_allclose(temp, [.1-.5*(300.1-BATH), .1, .1])

    def test_control_and_pair(self):
        args = dict(thermal_plane=1, thermal_layers=1,
                    mechanical_plane=1, mechanical_layers=1)
        control = study(**args)
        trial = study(**args, mechanical_cooling=True)
        for key in ("uniform", "gradient"):
            p1 = control[key]["history"]
            q1 = trial[key]["history"]
            self.assertNotIn("extra_temperature", control[key])
            self.assertEqual(trial[key]["extra_temperature"], "Q1")
            for k in ("tilt_nrad", "total_W", "extra_W"):
                self.assertAlmostEqual(p1[0][k], q1[0][k], places=12)
            self.assertAlmostEqual(q1[0]["fixed_pressure_change_W"], 0., places=14)
            self.assertGreater(abs(q1[-1]["fixed_pressure_change_W"]), 1e-10)
            self.assertLess(abs(q1[-1]["balance_W"]), 1e-9)
            self.assertLess(q1[-1]["mismatch_K"], 1e-9)
            self.assertGreater(abs(q1[-1]["tilt_nrad"]-p1[-1]["tilt_nrad"]), 1e-7)
        self.assertLess(trial["gradient_minus_uniform"]["max_abs_delta_K"], 2e-9)

    def test_invalid_and_exhausted(self):
        with self.assertRaises(ValueError):
            feedback(mechanical_cooling=True)
        trial = study(thermal_plane=1, thermal_layers=1,
                      mechanical_plane=1, mechanical_layers=1,
                      mechanical_cooling=True, max_steps=1)
        for key in ("uniform", "gradient"):
            self.assertIn("unresolved", trial[key])
            self.assertEqual(len(trial[key]["history"]), 1)
