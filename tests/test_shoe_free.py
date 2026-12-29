import unittest

import numpy as np

from benchmarks.shoe_free import equations, study


class FreePlanes(unittest.TestCase):
    def test_two_directions(self):
        evaluate = equations()
        for rise in ([.5,12.], [.8,13.75], [1.,16.]):
            _, tangent, _, _ = evaluate(np.array(rise), 1.25)
            for i, change in enumerate(1e-5*np.eye(2)):
                slope = (evaluate(rise+change,1.25)[0]-evaluate(rise-change,1.25)[0])/2e-5
                np.testing.assert_allclose(tangent[:,i], slope, atol=1e-8, rtol=1e-7)

    def test_two_equations(self):
        result = study()
        self.assertAlmostEqual(result["fold_s"], 1.239282777, places=8)
        low, high = result["brackets"]
        self.assertLess(low["determinant"],0)
        self.assertGreater(high["determinant"],0)
        for row in (low, high):
            self.assertTrue(300 < row["end_K"][0] < row["end_K"][1])
            np.testing.assert_allclose(row["production_K"], row["end_K"], rtol=0, atol=1e-8)
            self.assertLess(max(abs(v) for v in row["residual_J"]),1e-9)
            self.assertLess(abs(row["imbalance_J"]),1e-9)
        for shift in (-1e-5,0.):
            self.assertTrue(all("unresolved" in r for r in study(shift)["brackets"]))
