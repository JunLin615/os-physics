import unittest

import numpy as np
from scipy.optimize import linprog

from benchmarks.tank_design import compare, scenarios
from benchmarks.tank_timing import designs, feasible


class MeterTiming(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.inputs = scenarios()

    def test_no_disturbance(self):
        exact = designs(*self.inputs, delay_s=0., noise_W=0., bias_W=0.)
        for a, b in zip(exact, compare(*self.inputs, budget=2)):
            self.assertEqual(a["added"], b["added"])
            self.assertEqual(a["missed"], b["missed"])

    def test_delay_intervals(self):
        # Keep both nuisance zeros in an independent linear program.
        existing, active, records = self.inputs
        checked = sorted(set(existing+[3,5,7,10]))
        for record in records:
            expected = []
            for sign in (-1, 1):
                A, b = [], []
                for i, key in enumerate(("total_delta_W", "wall_delta_W")):
                    v = [0]+record[key]+[0]
                    for k in checked:
                        slope = v[k+1+sign]-v[k+1]
                        A.append([slope, float(i == 0), float(i == 1)])
                        b.append(v[k+1])
                limits = np.r_[.08-np.array(b), .08+np.array(b)]
                results = [linprog([c,0,0], np.vstack((A,-np.array(A))), limits,
                                   bounds=[(0,1),(-.1,.1),(-.1,.1)]) for c in (1,-1)]
                if results[0].success:
                    expected.append(sorted(sign*r.x[0] for r in results))
                else:
                    self.assertEqual(results[0].status, 2)
            np.testing.assert_allclose(feasible(record, checked, delay_s=1.), expected, atol=1e-10)

    def test_off_intervals(self):
        existing, active, records = self.inputs
        powered = designs(*self.inputs, budget=4, delay_s=1.)[0]
        best = designs(existing, range(16), records, budget=4, delay_s=1.)[0]
        self.assertEqual(best["added"], [3,5,7,10])
        self.assertLess(best["worst_abs_J"], .51*powered["worst_abs_J"])
        for bad in (-.1, 1.1, float("nan")):
            with self.assertRaises(ValueError):
                feasible(records[0], active, delay_s=bad)
