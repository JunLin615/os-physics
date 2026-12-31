import json
import unittest

import numpy as np

from os_physics import event_pulse, solid_pulse, solve
from os_physics._follower_events import coverage
from test_tracking_pulse import drive


def edge():
    job = drive(1,900)
    job["mount"]["steps"][0]["loads"]["shoe"]["translation_m"][0] = .001665
    return job


class FollowerEvents(unittest.TestCase):
    def test_cut(self):
        p = dict(skins=dict(a=[[0,1,2]],b=[[3,4,5]],c=[[6,7,8]]),
                 pairs=[dict(source="a",target=t,kn_Pa_m=1.,h_W_m2K=0.,search_m=.2)
                        for t in "bc"])
        x = np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,.1],[0,1,.1],[1,0,.1],
                      [0,0,.04],[0,1,.04],[1,0,.04]])
        y = x.copy()
        y[6:,0] += .5
        row, = coverage(p,x,y)["faces"]
        self.assertAlmostEqual(row["partner_fraction"],.75)
        self.assertAlmostEqual(row["covered_m2"],.5)
        self.assertEqual(row["closed_m2"],0.)
        x[3:6,2] = y[3:6,2] = -.1
        for law in p["pairs"]:
            law.update(competition="minimum_gap")
        self.assertEqual(coverage(p,x,y)["peak_fraction"],0.)
        x[3:6,2] = .01
        y[6:,2] *= -1
        row, = coverage(p,x,y)["faces"]
        self.assertAlmostEqual(row["closed_m2"],.5)
        self.assertAlmostEqual(row["changed_fraction"],1.)

    def test_prefix(self):
        j = edge()
        j["segments"] = [dict(j["segments"][0],dt_s=2e-6)]
        j["events"] = dict(max_step_s=2e-6,tolerance_s=4e-8,max_substeps=30,
                           follower_samples=2,coverage_fraction=.0002)
        r = solve(j)["response"]
        command, = r["commands"]
        self.assertAlmostEqual(command["time_s"],2e-6)
        self.assertAlmostEqual(sum(s["slip_J"] for s in r["steps"]),command["slip_J"])
        details = [s["stops"] for s in r["steps"]]
        self.assertTrue(any(c["coverage"]["limited"] for c in details))
        self.assertTrue(all(c["coverage"]["peak_fraction"]<=.0002 for c in details))
        self.assertTrue(any(0 in c["slip_changes"] and not c["partner_changes"] for c in details))
        cross = next(c for c in details if 4 in c["partner_changes"])
        self.assertGreater(np.linalg.norm(cross["shear_Pa"][4]),1e4)
        for e in command["events"]:
            a,b = e["bracket_s"]
            self.assertLessEqual(b-a,4.00001e-8)
        for c in details:
            np.testing.assert_allclose(np.add(c["source_work_J"],c["target_work_J"]),
                                       np.add(c["normal_work_J"],c["shear_work_J"]),atol=1e-17)

    def test_reentry(self):
        j = edge()
        j["follower"].update(reentry=True,current_area=True)
        j["segments"] = j["segments"][:2]+drive(1,-3000)["segments"][:2]
        j["mount"]["pairs"][0]["friction"]["reentry_rate_per_s"] = 2e5
        r = solve(j)
        a,b,c,d = r["response"]["steps"]
        self.assertEqual(a["stops"]["endpoint_area_m2"],b["stops"]["area_m2"])
        self.assertNotEqual(a["stops"]["endpoint_area_m2"],a["stops"]["area_m2"])
        self.assertEqual(d["stops"]["reentered"],[0,1])
        np.testing.assert_allclose(np.linalg.norm(d["stops"]["shear_Pa"][:2],axis=1),
                                   np.linalg.norm(a["stops"]["shear_Pa"][:2],axis=1)*np.exp(-.6))
        self.assertEqual(d["stops"]["slip_J"][:2],[0.,0.])
        pulse = r["pulse"]
        steps = pulse.pop("segments")
        start = solid_pulse.solve(**pulse,segments=steps[:2])
        token = json.loads(json.dumps(start["restart"]))
        rest = solid_pulse.solve(**pulse,restart=token,segments=steps[2:])
        self.assertEqual(rest["steps"],[c,d])
        for row in [a,b,c,d]:
            self.assertLess(abs(row["mechanical_residual_J"]),1e-14)
            self.assertLess(abs(row["thermal_residual_J"]),1e-11)

    def test_hold(self):
        j = drive(1,0)
        j["segments"] = [dict(dt_s=1e-6)]
        j["follower"].update(current_area=True,reentry=True)
        j["events"] = dict(max_step_s=1e-6,tolerance_s=1e-8,max_substeps=1,
                           follower_samples=2,coverage_fraction=.001)
        r = solve(j)["response"]
        self.assertFalse(r["commands"][0]["events"])
        row, = r["steps"]
        np.testing.assert_allclose(row["relative_m"],0.,atol=1e-16)
        self.assertLess(row["stops"]["coverage"]["peak_fraction"],1e-12)

    def test_invalid(self):
        with self.assertRaisesRegex(ValueError,"follower"):
            event_pulse.solve(model=dict(stops=[{}]),segments=[dict(dt_s=1)],
                              max_step_s=1,tolerance_s=.1,max_substeps=1,follower_samples=3)
