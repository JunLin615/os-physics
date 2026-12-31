import unittest
import json

import numpy as np

from os_physics import examples, layer_contact


def move(x):
    return dict(moves=[dict(face=["cap",side],translation_m=[x,0,0])
                       for side in ("z+","z-")])


def start(factor=1e-6):
    job = examples.load("analysis/layer_contact")
    job.update(holes=[],shape=[1,1],carry_friction=True,
               footprints={"cap":dict(shape=[2,1])}, travel_m=[{}],
               stages=[move(1e-5)], wear_m3_J=dict(upper=factor,lower=factor/2),
               wear_feedback=True)
    job["thermal"]["times_s"] = [0,1]
    job["fixtures"] = [dict(face=[name,side], fixed_axes=[0,1,2])
                       for name in ("cap","base","pad") for side in ("z+","z-")]
    job["interfaces"][1]["preload_Pa"] = 1e5
    return layer_contact.solve(**job)["stages"][0]


class WearPath(unittest.TestCase):
    def test_surface_and_loads(self):
        stage = json.loads(json.dumps(start()))
        first = dict(move(1e-5),heaters=[dict(face=["cap","z-"],power_W=2.)],
                     loads=[dict(face=["pad","z+"],force_N=[0,0,-3.])])
        a,b = layer_contact.worn_path(stage,times_s=[0,.5,1.5],
                                      stages=[first,move(0.)])["stages"]
        case = a["case"]
        self.assertEqual(len(case["patches"][1]["faces"]),12)
        self.assertEqual(len(case["patches"][1]["other"]),6)
        self.assertAlmostEqual(case["metadata"]["restart_adjustment_J"],0.,places=10)
        np.testing.assert_allclose(np.sum(case["steps"][0]["loads_N"],axis=0),[0,0,-3])
        projection = a["summary"][0]["friction_history"][1]["projection"]
        np.testing.assert_allclose(projection["retained_N"],[-32,0],atol=1e-10)
        np.testing.assert_allclose(projection["error_first_Nm"],0.,atol=1e-12)
        force = .0016*.2*41200
        new = force*.2*(1e5-41200)/1e11
        reverse = force*(1e-5-2*.2*41200/1e11)
        for step,f,w,heat in ((a,-force,new,1.),(b,force,reverse,0.)):
            row, = step["result"]["history"]
            self.assertAlmostEqual(row["resultants"][1]["force_N"][0],f)
            self.assertAlmostEqual(row["resultants"][1]["slip_work_J"],w,places=12)
            self.assertAlmostEqual(row["stored_J"],heat+w,places=10)
        self.assertAlmostEqual(sum(b["material_work_J"]["upper"]),new+reverse,places=12)
        self.assertAlmostEqual(b["summary"][0]["seats"][1]["cumulative_slip_work_J"],
                               .0016*.196+new+reverse,places=12)

    def test_remeshed_reentry(self):
        out = layer_contact.worn_path(start(0.), times_s=[0,1,2,3],
            stages=[move(1e-5)]*3, travel_m=[dict(cap=[.01,0]),dict(cap=[.08,0]),dict(cap=[.01,0])],
            reentry_rate_per_s=float(np.log(2)/2))
        a,b,c = out["summary"]
        self.assertAlmostEqual(a["seats"][1]["force_N"][0],-24.)
        self.assertEqual(b["overlap_m2"][1],0.)
        self.assertAlmostEqual(c["friction_history"][1]["reentered_m2"],.0012)
        self.assertAlmostEqual(c["seats"][1]["force_N"][0],-12.)
        audit = c["friction_history"][1]
        before = .0012 * 20000**2 / (2*1e11)
        self.assertAlmostEqual(audit["reentry_initial_J"],before,places=13)
        self.assertAlmostEqual(audit["reentry_stored_J"],before/4,places=13)
        self.assertAlmostEqual(audit["reentry_relaxation_J"],before*3/4,places=13)
        self.assertAlmostEqual(c["seats"][1]["slip_work_J"],0.,places=12)

    def test_edge_refinement_turn(self):
        # Common rigid quarter turn transports both shear and prescribed motion.
        stage = start(0.)
        rotated = move(0.)
        for m in rotated["moves"]:
            m["translation_m"][1] = 1e-5
        turn = {k:float(np.pi/2) for k in ("cap","base","pad")}
        a,b = layer_contact.worn_path(stage, times_s=[0,1,2], refine_edges=True,
            yaw_rad=[turn,{}], stages=[rotated,move(1e-5)])["stages"]
        for step, expected in ((a,[0,-32]),(b,[-32,0])):
            case = step["case"]
            self.assertEqual(len(case["patches"][1]["faces"]),16)
            self.assertAlmostEqual(case["metadata"]["restart_adjustment_J"],0.,places=10)
            seat = step["summary"][0]["seats"][1]
            np.testing.assert_allclose(seat["force_N"][:2],expected,atol=1e-8)
            self.assertAlmostEqual(seat["slip_work_J"],0.,places=12)

    def test_independent_turn(self):
        stage = start()
        step, = layer_contact.worn_path(stage, times_s=[0,.5], refine_edges=True,
            yaw_rad=[{"cap":float(np.pi/4)}], stages=[move(1e-5)])["stages"]
        summary, = step["summary"]
        area = .04**2 * (2*np.sqrt(2)-2)
        self.assertAlmostEqual(summary["overlap_m2"][1],area,places=12)
        self.assertAlmostEqual(summary["seats"][1]["force_N"][2],area*41200,places=7)
        row, = step["result"]["history"]
        self.assertGreater(row["resultants"][1]["slip_work_J"],0.)
        self.assertAlmostEqual(row["stored_J"],row["resultants"][1]["slip_work_J"],places=9)
