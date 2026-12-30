import unittest

from benchmarks.shoe_fold_history import continuation, study


class History(unittest.TestCase):
    def test_conditional(self):
        out = study(tolerance=.01)
        self.assertEqual(out["warm_roots"], 0)
        self.assertAlmostEqual(out["history_K"][1], 310., places=6)
        self.assertAlmostEqual(out["history_K"][2], 317.07106781, places=6)
        ref = out["conditional"]
        self.assertLess(ref["derivative"], 1.)
        t = ref["temperature_K"]
        self.assertAlmostEqual(2*(t-out["history_K"][1]),
                               out["dt_s"]*1e-6*ref["pressure_Pa"]*(320-t), places=10)
        self.assertLess(abs(out["conditional_error_K"]), 1e-7)

    def test_cold_and_unresolved(self):
        out = study(seed=False)
        self.assertEqual(out["history_K"], out["exact_cold_history_K"])
        for tol, index in ((.01, 1), (.0001, 0)):
            failed = study(tolerance=tol, limit=1)
            self.assertEqual(failed["failed_interval"], index)
            self.assertNotIn("history_K", failed)
        with self.assertRaises(ValueError):
            continuation(300., 1.)
