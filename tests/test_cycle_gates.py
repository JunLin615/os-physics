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
