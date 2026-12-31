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

    def test_meter_windows(self):
        from os_physics.holdout import asynchronous
        series = {"wall":dict(times_s=[0,1,3],values=[300,304,300],unit="K")}
        meters = dict(a=dict(channel="wall",unit="K",offset_s=1,
                             readings=[[-1,2,301],[0,0,None],[1,3,300]]),
                      b=dict(channel="wall",unit="K",readings=[[.5,.5,303]]))
        result = asynchronous(series,meters)
        self.assertEqual(result["a"]["mean_signed"],1)
        self.assertEqual(result["b"]["mean_signed"],-1)
        self.assertEqual([r["status"] for r in result["a"]["rows"]],["paired","missing","outside"])
        meters["b"]["unit"] = "C"
        with self.assertRaisesRegex(ValueError,"unit"):
            asynchronous(series,meters)

    def test_rooms(self):
        from benchmarks.rooms import study
        report = study()
        for key,rmse in (("T1",1.00939),("T2",.64161)):
            self.assertAlmostEqual(report["model"][key+"_all"]["rmse"],rmse,places=5)
            self.assertLess(report["persistence"][key+"_all"]["rmse"],rmse)
            self.assertEqual(report["model"][key+"_staggered"]["paired"],72)
