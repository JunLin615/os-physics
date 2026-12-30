import unittest

from benchmarks.platen_feedback import run


class Platen(unittest.TestCase):
    def test_constant_load(self):
        r = run(3, 4, 0., return_stroke=True)
        self.assertEqual(len(r["history"]), 8)
        for i, step in enumerate(r["history"], 1):
            self.assertAlmostEqual(step["force_N"], 10.)
            self.assertAlmostEqual(step["work_J"], .004*i)
            self.assertLess(abs(step["defect_J"]), 1e-15)

    def test_feedback(self):
        step = run(4, 8)["history"][-1]
        self.assertAlmostEqual(step["force_N"], 10.+2*step["shoe_K"])
        self.assertGreater(step["work_J"], .016)
        self.assertLess(abs(step["defect_J"]), 1e-15)
        self.assertLess(step["uncovered_J"], 1e-15)
        self.assertIn("unresolved", run(3, 4, limit_N=10.1))
