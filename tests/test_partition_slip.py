"""Synthetic moving strip, turning pad and opposing radial sweeps."""
import unittest

import numpy as np
from scipy.spatial.transform import Rotation

from os_physics import partition_response, project
from test_partition_integrals import shoe, exact
from test_partition_auto import square, job
from test_partition_remesh import run


def strip(dx=.0001, sides=8):
    case = shoe(0,dx)
    case["edits"][1]["advance"]["follower"]["slip_sides"] = sides
    return case


def spin(sides):
    case = strip(0.,sides)
    f = case["edits"][1]["advance"]["follower"]
    # Keep the quarter-circle stick region and the entire rotating pad
    # inside the receiving triangle.
    f["rotations"] = [{},{"bar":Rotation.from_rotvec([0,0,.001]).as_matrix().tolist()}]
    for pose in f["translations_m"]:
        pose["bar"][0] = .01
    return case


def result(case):
    return project.run(case,"partition_history")["history"][1]["interval"]


def crossed():
    a = square([[0,1,2],[0,2,3]])
    b = square([[0,1,3],[1,2,3]])
    # Each receiver crosses z=1. On the shared diagonal z runs from
    # 0.9 to 1.1. Distinct kernels stay on the old diagonal plane.
    b["nodes_m"][1][2] = .9
    b["nodes_m"][3][2] = 1.1
    case = job(a,b)
    case["edits"][0]["radial_origins_m"]["top"] = dict(
        partition="remesh",max_travel_m=.4,before=["a","b"],
        centers_m=dict(a=[0,0,0],b=[1,1,0]))
    return case


class Slip(unittest.TestCase):
    def test_strip(self):
        h = 1e-7
        r = partition_response.solve(nominal=strip(),plus=strip(.0001+h),
            minus=strip(.0001-h),step=h,method="paths")["steps"][-1]
        values = r["central"]["front_integrals"]
        height = .001/np.sin(.0012)
        self.assertAlmostEqual(values["sliding_m2"],(1-height/2)*height/.0002,delta=1e-4)
        self.assertAlmostEqual(values["slip_J"],exact(.0001)[2],delta=1e-6)
        step = result(strip())
        self.assertAlmostEqual(step["contact_J"],exact(.0001)[1],14)
        self.assertAlmostEqual(step["imbalance_J"],0.,10)
        self.assertAlmostEqual(step["contact_steps"][-1]["contact"]["located_slip_J"],
                               step["contact_J"],14)

    def test_spin(self):
        radius = .0002/(2*np.sin(.001/2))
        analytic = np.pi*radius**2/4
        width = 1.
        for sides in (8,16,32):
            c = result(spin(sides))["contact_steps"][-1]["contact"]
            a = c["carried_cone"]
            self.assertLess(a["inner_stick_m2"],analytic)
            self.assertGreater(a["outer_stick_m2"],analytic)
            self.assertLess(a["outer_stick_m2"]-a["inner_stick_m2"],width)
            width = a["outer_stick_m2"]-a["inner_stick_m2"]
            self.assertAlmostEqual(sum(s["area_m2"] for s in c["samples"]),.5)
        self.assertLess(width,.00031)

    def test_invalid(self):
        for k in (True,3,7,8.):
            with self.assertRaisesRegex(ValueError,"slip_sides"):
                result(strip(sides=k))

    def test_mixed_facet(self):
        a = square([[0,1,2],[0,2,3]])
        b = square([[0,1,2],[0,2,3]])
        center = np.array([.5,.5,0.])
        for i,factor in enumerate([1.,.9,1.1,.9]):
            b["nodes_m"][i] = (center+factor*(b["nodes_m"][i]-center)).tolist()
        case = job(a,b)
        case["edits"][0]["radial_origins_m"]["top"] = dict(
            before=["a","a"],after=["a","a"],centers_m=dict(a=center.tolist()))
        ledger = run(case)["materials"]["A"]
        # Midpoint of the new low-high edge lies in the old plane,
        # 55% of the way from the old low end. Each original pyramid
        # has volume 1/6 and just one endpoint per half changes depth.
        self.assertAlmostEqual(ledger["retreat_m3"],2*.55*.1/6,12)
        self.assertAlmostEqual(ledger["advance_m3"],2*.45*.1/6,12)

    def test_crossed(self):
        gauge = run(crossed())
        ledger = gauge["materials"]["A"]
        self.assertEqual(len(gauge["radial_atlas"]["exchange"]),4)
        self.assertGreater(ledger["advance_m3"],0.)
        self.assertGreater(ledger["retreat_m3"],0.)
        self.assertAlmostEqual(ledger["retreat_m3"]-ledger["advance_m3"],ledger["swept_m3"],12)
