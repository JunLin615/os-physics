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

    def test_motion(self):
        from os_physics.holdout import thermal_motion
        sensor = dict(times_s=[-1,1,3,9,11],offset_s=1,values_K=[300,302,304,310,None],datum_K=300)
        a = dict(source="A",temperatures=dict(t=sensor),motion_m=[[0,0],[1,-2e-6],[4,-8e-6]])
        b = dict(a,source="B",motion_m=[[-1,0],[2,-3e-6],[3,None],[6,0],[10,-20e-6],[11,0]])
        def fit():
            return thermal_motion({"run1":a},{"run2":b},max_gap_s=2)
        result = fit()
        r = result["evaluation"]["run2"]
        self.assertFalse(r["source_seen"])
        self.assertEqual(r["paired"],2)
        self.assertAlmostEqual(r["rmse_m"]*1e6,1/np.sqrt(2))
        self.assertEqual([row["unpaired"].get("t") for row in r["rows"]],
                         ["outside",None,None,"gap",None,"missing"])
        b["motion_m"][1][1] = 1.
        self.assertEqual(fit()["coefficient_m_K"],result["coefficient_m_K"])
        self.assertGreater(fit()["evaluation"]["run2"]["rmse_m"],.5)

    def test_motion_identification(self):
        from os_physics.holdout import thermal_motion
        t = dict(times_s=[0,1],values_K=[300,301],datum_K=300)
        a = dict(source="A",temperatures=dict(t=t,u=t),motion_m=[[0,0],[1,1]])
        with self.assertRaisesRegex(ValueError,"identifiable"):
            thermal_motion({"a":a},{"b":a},max_gap_s=2)

    def test_specimen(self):
        from os_physics import examples, project
        job = examples.load("analysis/specimen_motion")
        def solve():
            return project.run(job,"specimen_motion")
        report = solve()
        a = report["folds"]["a"]
        self.assertEqual(a["training_runs"],["b1","c1"])
        self.assertEqual(a["paired"],4)
        self.assertAlmostEqual(a["coefficient_m_K"][0]*1e6,-2)
        self.assertAlmostEqual(report["rmse_m"]*1e6,np.sqrt(2*2.5*(4/3)**2/3))
        job["runs"]["a2"]["motion_m"][1][1] = .1
        self.assertEqual(solve()["folds"]["a"]["coefficient_m_K"],a["coefficient_m_K"])
        job["runs"]["c1"]["motion_m"] = [[1,None],[5,0]]
        result = solve()
        self.assertIsNone(result["rmse_m"])
        self.assertEqual(result["folds"]["a"]["excluded_runs"],["c1"])
        self.assertEqual(result["folds"]["c"]["paired"],0)

    def test_raw_motion(self):
        from os_physics import examples
        r = examples.solve("analysis/raw_motion")
        a = r["converted"]["a"]
        np.testing.assert_allclose(a["motion_m"], [[.5,1e-6],[1,2e-6],[2,4e-6]])
        for row in a["registration"]:
            np.testing.assert_allclose(row["check_error_m"], [0,0,1e-6], atol=1e-14)
            self.assertLess(row["fit_rms_m"],1e-14)
        self.assertAlmostEqual(r["rmse_m"]*1e6,np.sqrt(1.75))

    def test_tracker_missing_and_epoch(self):
        from os_physics import examples, metrology
        raw = examples.load("analysis/raw_motion")["runs"]["a"]
        tracker = raw["tracker"]
        tracker["samples"][1] = None
        tracker["ticks"] = [10**18+i for i in [1,2,3]]
        tracker["sync"] = [[10**18,0],[10**18+3,3]]
        row = metrology.register(raw,[1,0,0])
        self.assertEqual(row["motion_m"][1],[2.,None])
        tracker["samples"][0]["marks"] = [[0,0,0],[1,0,0],[2,0,0]]
        with self.assertRaisesRegex(ValueError,"noncollinear"):
            metrology.register(raw,[1,0,0])
        tracker["ticks"][-1] += 1
        with self.assertRaisesRegex(ValueError,"bracketed"):
            metrology.register(raw,[1,0,0])

    def test_reference_pulses_and_temperature_standards(self):
        from os_physics import examples, metrology
        job = examples.load("analysis/raw_motion")
        run = job["runs"]["a"]
        wall = run["temperatures"]["wall"]
        del wall["K_per_unit"],wall["offset_K"]
        wall.update(reference_K=[[0,300],[1,300.5],[2,301]],check_K=[[3,301.7]],
                    check_sync=[[105,.51]])
        run["tracker"]["check_sync"] = [[11,.49]]
        result = metrology.raw_motion(**job)
        a = result["converted"]["a"]
        self.assertAlmostEqual(a["clock_checks"]["tracker"][0]["error_s"],.01)
        self.assertAlmostEqual(a["clock_checks"]["temperatures"]["wall"][0]["error_s"],-.01)
        fit = a["thermometer_fits"]["wall"]
        self.assertEqual(fit["outside_ticks"],[120])
        self.assertAlmostEqual(fit["check"]["errors_K"][0],-.2)
        self.assertEqual(fit["fit"]["rmse_K"],0.)
        self.assertAlmostEqual(result["rmse_m"]*1e6,np.sqrt(1.75))
        wall["check_sync"] = [[100,0]]
        with self.assertRaisesRegex(ValueError,"separate"):
            metrology.raw_motion(**job)
