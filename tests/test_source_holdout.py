import unittest
import numpy as np

from os_physics.holdout import by_source


class Holdout(unittest.TestCase):
    def test_source_weights(self):
        records = {k:dict(inputs=np.ones(n),observed=[v]*n)
                   for k,n,v in [("a",1,1),("b",5,3),("c",3,9)]}
        def solve():
            return by_source(records,lambda x,p:x*p,[1.],unit="K")["folds"]["c"]
        row = solve()
        self.assertAlmostEqual(row["parameters"][0],2.,places=6)
        self.assertAlmostEqual(row["mean_signed"],-7.,places=6)
        records["c"]["observed"] = [90]*3
        self.assertEqual(solve()["parameters"],row["parameters"])

    def test_trials(self):
        from benchmarks.fin_trials import study
        result = study()
        self.assertEqual(len(result["folds"]),3)
        for name,row in result["folds"].items():
            self.assertNotIn(name,row["training"])
            self.assertLess(row["solver_difference_K"],1e-9)
            self.assertEqual(len(row["six_rmse_K"]),6)
