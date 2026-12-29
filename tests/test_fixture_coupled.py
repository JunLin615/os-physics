import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.fixture_coupled import compare
from benchmarks.fixture_feedback import study


class Coupled(unittest.TestCase):
    def test_cross_term(self):
        def model(method, p, z, mp, mz):
            self.assertEqual((mp, mz), (p, z))
            value = 7*p*z+3*p-4*z
            return dict(history=[dict(tilt_nrad=value, extra_W=0., total_W=1.)],
                        path=dict(mean_stress_Pa=value*np.eye(3)))

        with patch("benchmarks.fixture_coupled.study", model):
            changes = compare(plane=(1, 3), layers=(2, 5))["changes"]
        self.assertEqual(changes["tilt_nrad"], dict(plane=34, thickness=9,
                                                  interaction=42, joint=85))
        np.testing.assert_equal(changes["mean_stress_Pa"]["interaction"], 42*np.eye(3))

    def test_partial(self):
        with patch("benchmarks.fixture_coupled.study", side_effect=RuntimeError("failed")):
            result = compare()
        self.assertEqual(len(result["rows"]), 4)
        self.assertFalse(result["changes"])
        for pair in ((1, 1), (True, 2), (3, 1)):
            with self.assertRaises(ValueError):
                compare(layers=pair)

    def test_interface_path(self):
        row = study(path_m=[.018,.004,.00041,.020,.004,.00041])
        self.assertIn("unresolved", row["path"])
        self.assertNotIn("unresolved", row)
