import unittest

from benchmarks.fixture_dynamic import defect


def sample(t, a, b):
    return dict(time_s=t, balance=dict(interpolated_residual_Ns=[a, b], endpoint_residual_Ns=.5))


class Defect(unittest.TestCase):
    def test_cancellation_and_unequal_steps(self):
        rows = [dict(time_s=0.), sample(1., 1., 2.), sample(3., -5., -1.)]
        row = defect(rows, 1.)
        self.assertEqual(row["status"], "unresolved")
        self.assertEqual(row["net_Ns"], [-4., 1.])
        self.assertEqual(row["absolute_sum_Ns"], [2., 7.])
        self.assertEqual(row["peak_step_mean_N"], [1., 2.5])
        self.assertEqual(row["peak_steps"], [1, 2])
        self.assertEqual(row["max_endpoint_N"], .5)
        self.assertEqual(defect(rows, 2.5)["status"], "within")
        self.assertEqual(defect(rows, .9)["status"], "outside")

    def test_straddling(self):
        rows = [dict(time_s=0.), sample(2., -2., 1.)]
        self.assertEqual(defect(rows)["peak_step_mean_N"], [0., 1.])
        for invalid in (sample(0., 1., 2.), sample(4., 3., 1.)):
            with self.assertRaises(ValueError):
                defect([rows[0], invalid])
