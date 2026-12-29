import unittest

from benchmarks.shoe_adaptive import audit, suffix


class AdaptiveShoe(unittest.TestCase):
    def test_equilibria_and_empty_tail(self):
        for temp in (300., 305., 320.):
            row = suffix(temp, 0.)
            self.assertEqual(row["equilibrium_error_K"], 0.)
            self.assertEqual(row["heat_J"], 0.)
        self.assertEqual(suffix(313., 1.)["times_s"], [1.])
        with self.assertRaises(ValueError):
            suffix(321., .5)

    def test_separated_time_and_energy(self):
        for temp in (306., 310., 315.):
            row = suffix(temp, .5)
            self.assertLess(abs(row["time_residual_s"]), 1e-9)
            self.assertLess(abs(row["heat_residual_J"]), 1e-9)
            self.assertLess(row["heat_J"], 0.)

    def test_implicit_prefix_and_distinct_tails(self):
        run = audit()
        self.assertEqual(run["continuous"]["final_K"], 300.)
        _, mid, hot = run["run"]["attempts"][0]["roots"]
        self.assertNotEqual(mid["adaptive"]["times_s"], hot["adaptive"]["times_s"])
        self.assertAlmostEqual(mid["adaptive"]["final_K"], 318.26774574)
        self.assertAlmostEqual(hot["adaptive"]["total_heat_J"], -38.11975752)
        self.assertAlmostEqual(hot["paths"][0]["minus_adaptive_K"], -.84471878)
        self.assertAlmostEqual(mid["paths"][0]["minus_adaptive_J"], 1.47976716)

    def test_unresolved_history(self):
        run = audit(iterations=2)
        self.assertFalse(run["run"]["complete"])
        hot = run["run"]["attempts"][0]["roots"][-1]
        self.assertNotIn("total_heat_J", hot["adaptive"])
        self.assertNotIn("final_change_K", hot["adaptive"])
