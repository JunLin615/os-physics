import unittest

from benchmarks.shoe_zeros import audit, events


class ZeroErrors(unittest.TestCase):
    def test_linear_pressure(self):
        self.assertEqual(events([0, .5, 1], [1., -1., 3.]),
                         [dict(entering=False, time_s=.25), dict(entering=True, time_s=.625)])

    def test_cancellation(self):
        r = audit()
        self.assertEqual(r["status"], "paired")
        release, close = r["errors"]
        self.assertAlmostEqual(release["implicit_residual_Pa"], -129050, delta=1.)
        self.assertGreater(close["interpolation_s"], .037)
        self.assertLess(close["integration_s"], -.042)
        self.assertAlmostEqual(close["total_s"], -.004652, places=5)
        self.assertAlmostEqual(close["total_s"], close["interpolation_s"]+close["integration_s"])

    def test_missing(self):
        r = audit(point_m=(.02,.005,0.))
        self.assertEqual(r["status"], "unpaired")
        self.assertEqual(len(r["sampled"]), 2)
        self.assertFalse(r["implicit"])
        self.assertNotIn("errors", r)
