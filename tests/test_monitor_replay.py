from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from os_physics import experiment_posterior as ep, port_history, segment_store
from test_experiment_posterior import job
from test_mount_posterior import level


class Replay(unittest.TestCase):
    def test_posterior(self):
        data = job()
        data["experiments"]["a"]["results"]["fine"] = level(0)
        data["experiments"]["b"]["results"]["short"] = level(8)
        r = ep.predict(**data,replay=dict(mesh=dict(levels=dict(a="fine")),
                                          time=dict(levels=dict(b="short"))))
        self.assertAlmostEqual(r["replay"]["mesh"]["probabilities"]["ab"],.25)
        self.assertEqual(r["replay"]["time"]["probabilities"],r["probabilities"])
        self.assertAlmostEqual(r["replay"]["time"]["target_change_rad"][1][0],
                               4*r["probabilities"]["ba"])
        self.assertEqual(data["scenarios"][0]["choices"]["a"],["mesh",0])

    def test_missing_edges(self):
        data = job()
        request = dict(scenarios={s["id"]:dict(times_s=[0,1,1,2,3],
            delta_rad=[None,[0,0],[0,0],[0,0],None],known=[False,True,True,False],
            factors_rad={}) for s in data["scenarios"]})
        path = dict(name="signal",experiment="b",design="B",dwell_s=1.5,
                    factors_rad={},continuous=request)
        r = ep.predict(**data,paths=dict(count=10,seed=0,series=[path]))
        b = r["paths"]["series"]["signal"]["continuous"]["bounds"]
        for k,lo,hi in (("outside_s",0,2),("longest_pass_s",1,3),("passing_suffix_s",0,3)):
            self.assertAlmostEqual(b["lower"][k]["mean"],lo)
            self.assertAlmostEqual(b["upper"][k]["mean"],hi)

    def test_projection(self):
        row = dict(displacement_m=np.zeros((3,3)).tolist())
        face = dict(nodes=[3,1,0],points_m=[[0,0,0],[1,0,0],[0,1,0]],
                    triangles=[[0,1,2]],history=[row,row])
        d = [[0,0,1],[0,0,1],[0,0,0],[0,0,1]]
        a,b = segment_store._projected_faces(dict(a=face),d)["a"]["history"]
        np.testing.assert_allclose(a["translation_m"],[0,0,1],atol=1e-14)
        np.testing.assert_array_equal(b["displacement_m"],0)

    def test_abort(self):
        def fail(pixel_sink):
            pixel_sink({"signal":1})
            raise RuntimeError("failed before second arm")
        with tempfile.TemporaryDirectory() as root:
            target = Path(root)/"page"
            with patch.object(port_history,"solve",fail):
                for bundle in (True,False):
                    with self.assertRaises(RuntimeError):
                        port_history.publish(target,bundle=bundle)
                    self.assertFalse(target.exists())
            target.write_bytes(b"old")
            with self.assertRaises(FileExistsError):
                port_history.publish(target)
            self.assertEqual(target.read_bytes(),b"old")

    def test_journal_jump_and_loss(self):
        from os_physics import examples
        pulse = examples.load("analysis/solid_pulse")
        pulse["readout"] = dict(surfaces=[[["a","face"],[[1,2,3]]],[["b","face"],[[5,6,7]]]],
            observations={k:dict(face=[k,"face"],datum=[k,"face"]) for k in "ab"})
        detector = dict(frame="bench",source="synthetic",origin_m=[-1,.2,.2],
            direction=[1,0,0],axes=[[0,1,0],[0,0,1]],baseline_m=1.8,
            exposures=[dict(near_s=[0,.03],far_s=[0,.03])],
            spot=dict(offsets_m=[[0,0],[-.199999,0]],power_W=[1,1],
                      near=dict(responsivity_A_W=1,minimum_A=1.5),
                      far=dict(responsivity_A_W=1,minimum_A=1.5)))
        with tempfile.TemporaryDirectory() as root:
            path = Path(root)/"db"
            segment_store.create(path,pulse,analysis="solid_pulse",source="test",revision="r")
            segment_store.advance(path,revision="r")
            with self.assertRaisesRegex(ValueError,"jump"):
                segment_store.expose(path,detector,near="a",far="b")
            out = segment_store.expose(path,detector,near="a",far="b",trajectory="bounds")
            trace = out["trajectory"]
            self.assertEqual(trace["times_s"],[0,.01,.01,.02,.03])
            self.assertEqual(trace["projection_s"],[.01])
            self.assertEqual(trace["known"],[True,True,False,False])
            self.assertEqual(trace["missing_indices"],[3,4])
            knots = []
            streamed = segment_store.expose(path,detector,near="a",far="b",trajectory="bounds",
                                           knot_sink=lambda *row:knots.append(row))
            self.assertNotIn("trajectory",streamed)
            self.assertEqual(streamed["exposures"],out["exposures"])
            self.assertEqual(knots,list(zip(trace["times_s"],trace["reading_rad"],[True]+trace["known"])))
