from math import cos, sin, pi
import unittest

from os_physics import partition_contact
from test_partition_spin import turn
from test_partition_arc import pivot
from test_partition_windows import interval


def counter():
    job = pivot()
    f = job["edits"][1]["advance"]["follower"]
    f.update(projection_order=18,
             start_rotations={"bar":turn(-.6),"seat":turn(.8)},
             rotations=[{"bar":turn(.6),"seat":turn(-.8)}])
    return job


def elastic(n):
    job = counter()
    a = job["edits"][1]["advance"]
    a["fixed"].remove(2)
    f = a["follower"]
    f.update(elastic_substeps=n)
    f["expected"] = partition_contact.registration(job["reference"],fixed=a["fixed"],skins=f["skins"])
    return job


def impulse(r):
    return sum(s["contact"]["normal_impulse_Ns"] for s in r["contact_steps"])


class Turn(unittest.TestCase):
    def test_counter(self):
        r = interval(counter())
        self.assertAlmostEqual(impulse(r),50*pi/2/2.8,9)
        self.assertEqual(r["substeps"],7)
        for h in r["projection_windows"]["histories"]:
            self.assertEqual([s["state"] for s in h["spans"]],
                             ["unprojected","pressed","unprojected"])

    def test_rock(self):
        job = counter()
        a = job["edits"][1]["advance"]
        def tilt(x):
            return [[cos(x),0,sin(x)],[0,1,0],[-sin(x),0,cos(x)]]
        f = a["follower"]
        f.update(start_rotations={"seat":tilt(-.06)},rotations=[{"seat":tilt(.06)}],
                 start_m={"bar":[0,0,-.01]},translations_m=[{"bar":[0,0,-.01]}],
                 load_changes=[dict(time_s=.3,cell_power_W=[0.,0.,1.])])
        f["expected"] = partition_contact.registration(job["reference"],fixed=a["fixed"],
            skins=f["skins"],load_changes=f["load_changes"])
        r = interval(job)
        # gap = x sin(theta) + .01 (1 - cos(theta))
        expected = 1e5*((1-cos(.06))/6-.005*(.06-sin(.06)))/.12
        self.assertAlmostEqual(impulse(r),expected,9)
        self.assertAlmostEqual(r["input_J"],.7)
        self.assertAlmostEqual(r["imbalance_J"],0.,9)
        self.assertEqual(r["substeps"],3)

    def test_deformed(self):
        r = interval(elastic(2))
        self.assertTrue(r["projection_windows"]["predictor_only"])
        self.assertEqual(r["substeps"],14)
        self.assertGreater(impulse(r),0.)
        self.assertAlmostEqual(r["imbalance_J"],0.,9)
        for s in r["contact_steps"]:
            self.assertLess(s["residual_N"],1e-7)
            u = s["structure"]["displacement_m"][0][2]
            for q in s["contact"]["samples"]:
                if q["target"]:
                    w = (2/3 if q["quadrature"]==2 else 1/6)
                    self.assertAlmostEqual(q["gap_m"],w*u-.001,11)

    def test_invalid(self):
        for name,value in [("projection_order",1),("elastic_substeps",True)]:
            job = counter()
            job["edits"][1]["advance"]["follower"][name] = value
            with self.assertRaisesRegex(ValueError,name):
                interval(job)
