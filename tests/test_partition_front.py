import unittest
import numpy as np
from scipy.spatial.transform import Rotation
from os_physics import project,partition_response
from test_partition_paths import crossing


def tilt(delta=0.):
    job = crossing()
    a = job["edits"][1]["advance"]
    f = a["follower"]
    # Rotate the bar so the two quadrature heights separate at lift-off.
    f.update(split=False,material_roots=True,resolve_closing=True,opening_scan=2,
             rotations=[{}, {}, {"bar":Rotation.from_rotvec([.0012+delta,0,0]).as_matrix().tolist()}])
    return job


class Front(unittest.TestCase):
    def test_local_path(self):
        h = 1e-6
        rows = partition_response.solve(nominal=tilt(),plus=tilt(h),minus=tilt(-h),
                                         step=h,method="paths")["steps"]
        roots = [r for r in rows if r["opening_roots"][0] or r["closing_roots"][0]]
        self.assertEqual(len(roots),4)
        # u is the fraction through the final third. The tilted material
        # point adds y sin(angle*u) to the translating gap in metres.
        for row,y,offset,rate in zip(roots,[2/3,1/6,1/6,2/3],
                                    [-.001,-.001,.002,.002],[.003,.003,-.003,-.003]):
            u = 3*row["nominal"]["time_s"]-2
            angle = .0012
            self.assertAlmostEqual(offset+rate*u+y*np.sin(angle*u),0.,12)
            derivative = -y*u*np.cos(angle*u)/(rate+y*angle*np.cos(angle*u))/3
            self.assertAlmostEqual(row["central"]["time_s"],derivative,delta=2e-5)
            name,partner = ("opening_roots","seat") if rate>0 else ("closing_roots","other")
            for root in row[name]:
                self.assertLessEqual(root["bracket_s"][1]-root["bracket_s"][0],1e-11)
                self.assertEqual(root["end_partners"],[[partner,0]]*(2 if y==1/6 else 1))
        for side in ("nominal","central"):
            result = rows[-1][side]
            self.assertAlmostEqual(sum(result["interval_contact_J"].values()),
                                   result["slip_J"]+result["released_J"],8)

    def test_partner_inside_bracket(self):
        case = tilt(.0028)
        options = case["edits"][1]["advance"]["follower"]
        options["opening_scan"] = 1
        interval = project.run(case,"partition_history")["history"][1]["interval"]
        event = interval["contact_steps"][2]
        self.assertEqual(event["opening_root"]["end_partners"],[["seat",0]])
        self.assertEqual(interval["contact_steps"][-1]["contact"]["samples"][0]["target"],"other")
        self.assertAlmostEqual(interval["imbalance_J"],0.,10)
