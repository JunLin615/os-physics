import unittest

import numpy as np

from os_physics import stage_reaction
from os_physics._stage_windows import partition
from test_stage_area_memory import moving


def excursion():
    case = moving(period_s=1e-5)["job"]
    case.update(event_s=2e-7, partner_leaves=32)
    case["mount"]["preload"]["displacement_m"][1] = [-4e-9,0.,0.]
    case["loads"] = [dict(loads_N=[[0]*3,[-16000,0,0]]+[[0]*3]*8)]
    return case


class Windows(unittest.TestCase):
    def test_turn(self):
        # Tilt about y at the left edge. The target's left edge at z=0
        # stays on the source plane, so only x<1 yields positive area.
        a = np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.]])
        path = np.array([[a,a+[x,0.,0.]] for x in (.5,1.,1.5)])
        path[:,1,1,2] = [-.1,0.,.1]
        for arc in (path, path[:,:,::-1]):
            spans = partition(arc,np.array([0.,0.,1.]),1/1024,128)
            self.assertEqual([x[2] for x in spans],["overlap","unknown","apart"])
            self.assertLessEqual(spans[1][0],.5)
            self.assertGreaterEqual(spans[1][1],.5)
            self.assertLess(spans[1][1]-spans[1][0],.01)
        self.assertEqual(partition(path,np.array([0.,0.,1.]),.01,1),[[0.,1.,"unknown"]])

    def test_hidden(self):
        case = excursion()
        coarse = stage_reaction.coupled(**dict(case, partner_leaves=None),budget=1)
        self.assertTrue(coarse["complete"])
        self.assertFalse(any(r["stops"]["changed"] for r in coarse["pulse"]["steps"]))
        page = stage_reaction.coupled(**case,budget=1)
        row, = page["intervals"]
        self.assertLess(row["end_s"],1e-6)
        self.assertEqual(row["partner_probes"][0]["trial_end_s"],1e-5)
        self.assertTrue(row["partner_windows"])
        self.assertIn([0,0,1],page["pulse"]["steps"][-1]["stops"]["entered_pairs"])
        a,b = row["solid_bracket_s"]
        self.assertLessEqual(b-a,case["event_s"])
        with self.assertRaisesRegex(ValueError,"mismatch"):
            stage_reaction.coupled(**dict(case, partner_leaves=16),checkpoint=page["checkpoint"])

    def test_bad_budget(self):
        with self.assertRaisesRegex(ValueError,"partner_leaves"):
            stage_reaction.coupled(**dict(excursion(),partner_leaves=True))
