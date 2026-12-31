import unittest

import numpy as np
from os_physics import project,partition_response
from test_partition_paths import crossing
from test_partition_front import tilt


def narrow(end=.334):
    case = crossing()
    f = case["edits"][1]["advance"]["follower"]
    f.update(split=False,opening_scan=1,material_roots=True,resolve_closing=True,
             translation_windows=True,front=True)
    f["translations_m"][-1]["other"][2] = .002/end
    return case


def interval(job):
    return project.run(job,"partition_history")["history"][1]["interval"]


class Windows(unittest.TestCase):
    def test_bracket(self):
        case = narrow()
        r = interval(case)
        start,mid,end = r["contact_steps"][-4:-1]
        self.assertAlmostEqual(start["elapsed_s"],7/9,10)
        self.assertAlmostEqual(end["elapsed_s"],(2+.334)/3,10)
        self.assertEqual(len(start["opening_root"]["sites"]),3)
        self.assertEqual(len(end["closing_root"]["sites"]),3)
        self.assertEqual(mid["contact"]["front"]["closed_m2"],0.)
        self.assertAlmostEqual(r["imbalance_J"],0.,10)
        case["edits"][1]["advance"]["follower"]["translation_windows"] = False
        self.assertFalse(any("opening_root" in s for s in interval(case)["contact_steps"]))

    @unittest.expectedFailure  # #2855
    def test_microseconds(self):
        result = interval(narrow(.33334))
        self.assertAlmostEqual(result["contact_steps"][-2]["elapsed_s"],(2+.33334)/3,10)

    def test_tilt(self):
        def tilted(h):
            case = tilt(h)
            f = case["edits"][1]["advance"]["follower"]
            for k in ("opening_time_s","material_roots","resolve_closing","opening_scan"):
                del f[k]
            f["front"] = True
            return case
        h = 1e-6
        row = partition_response.solve(nominal=tilted(0),plus=tilted(h),minus=tilted(-h),
                                       step=h,method="paths")["steps"][-1]
        # y sin(theta) <= .001 defines a trapezoid inside the right triangle.
        height = .001/np.sin(.0012)
        self.assertAlmostEqual(row["nominal"]["front_closed_m2"],height-.5*height**2,12)
        self.assertAlmostEqual(row["nominal"]["closed_m2"],.5)
        slope = -(1-height)*height/np.tan(.0012)
        self.assertAlmostEqual(row["central"]["front_closed_m2"],slope,delta=.001)
        for side in ("nominal","central"):
            np.testing.assert_allclose(sum(map(np.array,row[side]["shear_N"].values())),0.,atol=1e-10)
        case = tilt()
        case["edits"][1]["advance"]["follower"]["translation_windows"] = True
        with self.assertRaisesRegex(ValueError,"fully fixed"):
            interval(case)
