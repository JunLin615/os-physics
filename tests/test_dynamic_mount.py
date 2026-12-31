import json
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from os_physics import archive_monitor as monitor, examples, project, segment_store as store
from test_partition_contact import case
from test_stage_servo import carriage


class Dynamic(unittest.TestCase):
    def setUp(self):
        work = TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.path = work.name+"/db"

    def test_resume(self):
        job = examples.load("workflow/hot_readout")
        pulse = project.run(job,"workflow")["steps"]["pulse"]["case"]
        detector = job["steps"][-1]["case"]
        labels = dict(near="optic",far="reference")
        store.create(self.path,pulse,analysis="solid_pulse",source="test",revision="r")
        store.advance(self.path,revision="r",budget=3)
        token = store.expose(self.path,detector,budget=4,**labels)["checkpoint"]
        store.advance(self.path,revision="r")
        with self.assertRaisesRegex(ValueError,"checkpoint"):
            store.expose(self.path,dict(detector,baseline_m=1),checkpoint=token,**labels)
        while True:
            out = store.expose(self.path,detector,budget=2,checkpoint=json.loads(json.dumps(token)),**labels)
            if "checkpoint" not in out:
                break
            token = out["checkpoint"]
        self.assertEqual(out["exposures"],store.expose(self.path,detector,**labels)["exposures"])
        windows = [r["near_s"] for r in detector["exposures"]]
        traced = monitor._design(dict(pulse=self.path,trajectory=True,**labels),detector,windows)
        trace = traced["trajectory"]
        self.assertTrue(trace["complete"])
        self.assertEqual(trace["times_s"][0],min(map(min,windows)))
        self.assertEqual(trace["times_s"][-1],max(map(max,windows)))
        self.assertGreater(len(trace["times_s"]),2)
        with self.assertRaisesRegex(ValueError,"inertial"):
            monitor._design(dict(pulse=self.path,translation={}),detector,[[0,1]])

    def test_stage(self):
        job = carriage()
        shift,spin,pivot,_ = monitor._monitor_sources.stage_clock(job,"X",job["frame"])
        self.assertAlmostEqual(list(shift)[-1][3][0],6/16e6*(1-5*np.exp(-4)),places=15)
        np.testing.assert_allclose(list(spin)[-1][3],0,atol=1e-15)

    def test_partition(self):
        job = case()
        # Use a sloped downstream facet with nonzero area along the fixed ray.
        job["reference"]["faces"]["bottom"] = [[6,7,8]]
        store.create(self.path,job,analysis="partition_history",source="test",revision="r")
        store.advance(self.path,revision="r")
        part = dict(index=1,faces=[["bar","A","top"],["seat","C","bottom"]],
                    observations={k:dict(face=f,datum=["seat","bottom"]) for k,f in
                                  (("a",["bar","top"]),("b",["seat","bottom"]))})
        spec = dict(path=self.path,partition=part)
        detector = dict(frame="bench",source="synthetic",origin_m=[.2,.2,1],direction=[0,0,-1],
                        axes=[[1,0,0],[0,-1,0]],baseline_m=.6,
                        spot=dict(offsets_m=[[0,0]],power_W=[1],
                                  near=dict(responsivity_A_W=1),far=dict(responsivity_A_W=1)))
        options = dict(detector=detector,near="a",far="b",windows_s=[[.5,1]])
        row = monitor.expose(**spec,**options)["exposures"][0]
        self.assertAlmostEqual(row["covered_slip_J"],.048)
        self.assertAlmostEqual(row["reading_rad"][0],np.arctan2(.0025,.6))
        np.testing.assert_allclose(row["mount_rigid_rad"],0,atol=1e-14)
        with self.assertRaisesRegex(ValueError,"already"):
            monitor.expose(**spec,**options,stage={})

    def test_rebind(self):
        job = case()
        job["reference"]["faces"]["bottom"] = [[6,7,8]]
        job["edits"].append(dict(job["edits"][1],time_s=2.))
        store.create(self.path,job,analysis="partition_history",source="test",revision="r")
        store.advance(self.path,revision="r")
        bindings = [dict(index=i,faces=[["bar","A","top"],["seat","C","bottom"]],
                    observations={k:dict(face=f,datum=["seat","bottom"]) for k,f in
                                  (("a",["bar","top"]),("b",["seat","bottom"]))}) for i in (1,2)]
        detector = dict(frame="bench",source="synthetic",origin_m=[.2,.2,1],direction=[0,0,-1],
                        axes=[[1,0,0],[0,-1,0]],baseline_m=.6,
                        spot=dict(offsets_m=[[0,0]],power_W=[1],
                                  near=dict(responsivity_A_W=1),far=dict(responsivity_A_W=1)))
        options = dict(detector=detector,near="a",far="b",windows_s=[[0,2],[0,1],[1,2]])
        out = monitor.expose(self.path,partition=dict(bindings=bindings),**options,
            identity_paths=dict(capacity=["capacity_J_m3K"],clock=["edits",2,"time_s"]))
        self.assertEqual(out["identity_inputs"]["clock"]["value"],2.)
        self.assertEqual(out["identity_inputs"]["capacity"]["value"],job["capacity_J_m3K"])
        full,left,right = out["exposures"]
        self.assertEqual(full["knots_s"],[0.,.5,1.,1.,1.5,2.])
        self.assertAlmostEqual(full["covered_slip_J"],.096)
        self.assertAlmostEqual(full["reading_rad"][0],np.arctan2(.00125,.6))
        for plane in ("near","far"):
            self.assertAlmostEqual(full["planes"][plane]["mean_K"],
                .5*(left["planes"][plane]["mean_K"]+right["planes"][plane]["mean_K"]))
        with self.assertRaisesRegex(ValueError,"consecutive"):
            monitor.expose(self.path,partition=dict(bindings=bindings[::-1]),**options)
