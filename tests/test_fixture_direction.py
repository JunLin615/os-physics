import unittest
from itertools import combinations

import numpy as np

from benchmarks.fixture_feedback import study, _reflected_path
from benchmarks.fixture_flux import _tetra
from benchmarks.fixture_transfer import SIZE


class Direction(unittest.TestCase):
    def test_shear(self):
        counts = (2, 1, 2)
        xyz = _tetra(counts, 3)[0]
        edges = np.array(list(combinations(range(len(xyz)), 2)))
        # u_z = a x², sigma_xz = 2 mu a x along the physical line.
        def u(points):
            return points[:, :1]**2*[0., 0., 1e-4]
        motion = dict(displacement_m=u(xyz), mid_edges=edges,
                      mid_displacement_m=u(xyz[edges].mean(axis=1)))
        line = np.array([[0., .31, .21], [1., .31, .21]])*SIZE
        result = _reflected_path(line, counts, np.zeros(len(xyz)), motion)
        self.assertEqual(result["endpoints_m"], line.tolist())
        peak = 56e9*1e-4*SIZE[0]
        self.assertAlmostEqual(result["mean_stress_Pa"][0][2], peak/2)
        self.assertAlmostEqual(result["std_stress_Pa"][2][0], peak/np.sqrt(12))
        for part in result["segments"]:
            self.assertAlmostEqual(part["mean_stress_Pa"][2][0],
                                   peak*(part["start_fraction"]+part["end_fraction"])/2)

    def test_feedback(self):
        for kwargs in (dict(depth=True), dict(depth=6), dict(reverse_z=True)):
            with self.assertRaises(ValueError):
                study(**kwargs)
        row = study("P1", reverse_z=True, depth=1)
        self.assertTrue(row["reverse_z"])
        self.assertEqual(row["depth"], 1)
        self.assertLess(abs(row["history"][-1]["balance_W"]), 1e-10)
        self.assertGreater(row["path"]["std_stress_Pa"][2][2], 0.)
