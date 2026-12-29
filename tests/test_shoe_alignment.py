import unittest
from unittest.mock import patch

from benchmarks.shoe_alignment import alignment, study


def series(a, b):
    return dict(frame="fixture", a=dict(nodes_m=[[0,0,0],[1,0,0],[0,1,0]], triangles=[[0,1,2]]),
                area_history=dict(window_s=[0,1], times_s=[0,1], signed_pressure_Pa=[[a]*3, [b]*3]))


class Alignment(unittest.TestCase):
    def test_local_cancellation(self):
        # M differs from both I and D on (3/4,1) over 1/2 m².
        i, m, d = series(1, -3), series(-3, 1), series(-1, -1)
        r = alignment(dict(I=i, M=m, D=d, F=d))
        self.assertAlmostEqual(r["net_change_m2_s"]["IM"], 0.)
        self.assertAlmostEqual(r["canceled_m2_s"]["IMD"], .125)
        self.assertAlmostEqual(r["disagreement_m2_s"]["IM"], .25)
        self.assertAlmostEqual(r["canceled_m2_s"]["IDF"], 0.)

    def test_grid_validation(self):
        a, b = series(1, -1), series(1, -1)
        b["area_history"]["times_s"] = [0,2]
        with self.assertRaisesRegex(ValueError, "matched"):
            alignment(dict(I=a, M=b, D=a, F=a))
        with self.assertRaisesRegex(ValueError, "multiple"):
            study(steps=3, dense=8)

    def test_reversal(self):
        r = study(steps=1, dense=2, fine=(2,2,2))
        self.assertNotIn("unresolved", r)
        self.assertAlmostEqual(1e6*r["disagreement_m2_s"]["IM"], .06989, places=5)
        self.assertGreater(r["canceled_m2_s"]["IMD"], 0.)

    @patch("benchmarks.shoe_alignment.implicit", side_effect=RuntimeError("failed step"))
    @patch("benchmarks.shoe_alignment.request", return_value=series(-1, 1))
    def test_failure(self, *_):
        r = study(steps=1, dense=1)
        self.assertEqual(r["stage"], "implicit")
        self.assertEqual(r["unresolved"], "failed step")
        self.assertNotIn("disagreement_m2_s", r)
