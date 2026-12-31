import unittest

from os_physics import bench, posts
from os_physics._cycle_gates import evaluate, _sign_run


class Phase(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.job = posts.periodic()
        cls.r = bench.solve(**cls.job)

    def replay(self, missing=(), **settings):
        from os_physics.ray_monitor import solve
        faces = self.r["mount"]["observations"]
        detector = self.job["detector"]
        ref = solve(near=faces["optic"], far=faces["reference"], **detector)["reference"]
        return evaluate(self.r["samples"], ref, .01, 18, self.r["repetition"], missing,
                        **dict(self.job["phase_check"], **settings))

    def test_period(self):
        check = self.r["periodic"]
        self.assertEqual(check["first_confirmed_cycle"], 5)
        self.assertEqual(check["deadline_unconfirmed"], 0)
        self.assertGreater(self.r["repetition"]["failed_fraction"], 0)
        last = check["rows"][-1]["gates"][0]
        self.assertEqual(last["signed_run"], [0, 4])
        self.assertAlmostEqual(last["far"]["missed_J"], .06)
        self.assertAlmostEqual(last["far"]["charge_C"], .09)
        self.assertEqual(last["far"]["interval_s"], [2641, 2701])
        self.assertEqual(_sign_run(-2., 4, 1.), -1)

    def test_gap_in_interpolation(self):
        # 2601 precedes the gate but participates in its first moment.
        r = self.replay([2601])
        self.assertEqual(r["deadline_failed"], 0)
        self.assertEqual(r["deadline_unconfirmed"], 1)
        self.assertEqual(r["unavailable_fraction"], .1)
        self.assertIsNone(r["rows"][-1]["gates"][0]["observed_rad"])
        self.assertEqual(self.replay([2601], max_far_loss_J=.04)["deadline_failed"], 1)

    def test_invalid(self):
        with self.assertRaisesRegex(ValueError, "period"):
            self.replay(windows_s=[[200, 610]])

    def test_advance_only_remaining_cycles(self):
        from unittest.mock import patch
        from os_physics import surface_contact
        advance = surface_contact._advance
        windows = []

        def observe(**kwargs):
            out = advance(**kwargs)
            if "times_s" in out:
                windows.append((kwargs.get("start",0),len(out["history"])))
            return out

        with patch.object(surface_contact,"_advance",side_effect=observe):
            r = bench.solve(**dict(self.job,cycles=3,max_extra_cycles=4))
        self.assertEqual(windows,[(0,55),(55,18),(73,18)])
        control = r.pop("continuation")
        self.assertEqual(control["status"],"confirmed")
        self.assertEqual(control["nominal_deadline"]["deadline_failed"],1)
        self.assertEqual(control["added_cycles"],2)
        self.assertEqual(r,self.r)

    def test_unresolved_budget(self):
        r = bench.solve(**dict(self.job,cycles=3,max_extra_cycles=1))
        self.assertEqual(r["continuation"]["status"],"unresolved")
        self.assertEqual(r["continuation"]["end_s"],2401)
        with self.assertRaisesRegex(ValueError,"max_extra_cycles"):
            bench.solve(**dict(self.job,phase_check=None,max_extra_cycles=1))

    def test_mechanical_phase(self):
        phase = self.replay([2601])
        self.assertIsNone(phase["rows"][0]["physical_pair"])
        self.assertTrue(phase["rows"][-1]["physical_pair"])
        self.assertEqual(phase["deadline_unconfirmed"], 1)
        self.assertGreater(self.r["repetition"]["rows"][-1]["previous"]["max_delta_m"], 0)
        strict = self.replay(limit_m=0.)
        self.assertFalse(strict["rows"][-1]["physical_pair"])
        self.assertEqual(strict["deadline_failed"], 1)
