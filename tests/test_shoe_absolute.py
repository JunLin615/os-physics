import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.shoe_absolute import absolute
from benchmarks.shoe_face import study
from benchmarks.shoe_face_rates import integrate
from benchmarks.shoe_switch import compare


class CommonDuration(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.warm = study()["trials"][2]["end_K"]

    def test_shared_duration(self):
        target = absolute(self.warm)["target"]
        for key in ("lower", "upper"):
            path = target[key]
            self.assertEqual(path["step_s"], 5.)
            for row in path["attempts"]:
                self.assertLess(row["substitution_J"], 1e-9)
        self.assertAlmostEqual(target["separation_K"], 10.208214, places=5)
        self.assertEqual(target["lower"]["above_bath_K"], 0.)
        self.assertGreater(target["upper"]["above_bath_K"], .35)
        self.assertEqual(target["detached"]["end_K"], [300.]*8)

    def test_short_duration(self):
        target = absolute(self.warm, 2.)["target"]
        self.assertEqual(target["detached"]["substitution_J"], 0.)
        for key in ("lower", "upper"):
            self.assertIn("minimum", target[key]["unresolved"])
            self.assertNotIn("end_K", target[key])
        for dt in (0., np.inf, np.nan):
            with self.assertRaises(ValueError):
                absolute(self.warm, dt)

    def test_repeat_and_repartition(self):
        # Repartitioning an unchanged bath leaves the ODE endpoint invariant.
        def last(n):
            return integrate(self.warm, 1e-9, baths_K=(290.,)*n, hold_s=.025/n,
                             consistent_fraction=.5)[-1]
        single, split = last(1), last(3)
        np.testing.assert_allclose(single["end_K"], split["end_K"], rtol=0., atol=1e-7)
        self.assertAlmostEqual(single["cumulative_inward_J"], split["cumulative_inward_J"], places=7)

    def test_insulated(self):
        report = compare([300.]*27, .5, (1,), divisions=2, cycles=2, hold_s=.01)
        self.assertEqual([r["bath_K"] for r in report["reference"]], [290., 320.]*2+[290.])
        for hold in report["reference"]:
            self.assertEqual(hold["cumulative_inward_J"], 0.)
            self.assertEqual(hold["end_K"], [300.]*27)
        for hold in report["implicit"][0]["holds"]:
            self.assertEqual(hold["end_error_K"], 0.)
        for bad in (dict(cycles=0), dict(hold_s=-1), dict(divisions=2)):
            with self.assertRaises(ValueError):
                compare(self.warm, .5, **bad)

    def test_partial_reference(self):
        from scipy.integrate import solve_ivp
        def first(rhs, interval, y, **kwargs):
            if rhs(0., y)[-1] >= 0:
                raise RuntimeError("warm bath failed")
            return solve_ivp(rhs, interval, y, **kwargs)
        with patch("benchmarks.shoe_face_rates.solve_ivp", first):
            result = compare(self.warm, .5, (1,), cycles=2, hold_s=.01)
        self.assertEqual(result["reference_unresolved"], "warm bath failed")
        self.assertEqual(len(result["reference"]), 1)
        rows = result["implicit"][0]["holds"]
        self.assertEqual(len(rows), 5)
        self.assertIn("end_error_K", rows[0])
        self.assertNotIn("end_error_K", rows[1])
