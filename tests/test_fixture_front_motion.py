import unittest

import numpy as np

from benchmarks.fixture_front_motion import study, swept


class FrontMotion(unittest.TestCase):
    def test_linear_motion(self):
        start = np.tile(np.linspace(-.25, .75, 3)[:, None], (1, 5))
        path = dict(start_nm=start, end_nm=start-.5, rate_nm_s=np.full_like(start, -.25))
        previous = [0., .002*.008+1e-19]
        for d in (0, 2, 5):
            r = swept(path, 2., d)
            self.assertGreaterEqual(r["lower_m2"], previous[0])
            self.assertLessEqual(r["upper_m2"], previous[1])
            self.assertLessEqual(r["lower_m2"], .5*.002*.008)
            self.assertGreaterEqual(r["upper_m2"], .5*.002*.008)
            previous = [r["lower_m2"], r["upper_m2"]]
        self.assertLess(previous[1]-previous[0], .1*.002*.008)

    def test_midstep_return_and_control_only(self):
        one = np.ones((3, 5))
        path = dict(start_nm=-one, end_nm=-one, rate_nm_s=5*one)
        self.assertAlmostEqual(swept(path, 1., 0)["lower_m2"], .002*.008)
        short = dict(start_nm=-.04*one, end_nm=-.54*one, rate_nm_s=.5*one)
        self.assertAlmostEqual(swept(short, 1., 0)["lower_m2"], .002*.008)
        path["rate_nm_s"] = 3*one
        self.assertEqual(swept(path, 1., 2)["lower_m2"], 0.)
        self.assertEqual(swept(path, 1., 2)["upper_m2"], 0.)
        path["rate_nm_s"] = one
        self.assertEqual(swept(path, 1., 0)["upper_m2"], 0.)
        with self.assertRaises(ValueError):
            swept(path, 0., 2)
        self.assertIn("unresolved", study(dict(unresolved="failed")))

    def test_pair_registration(self):
        one = np.ones((3, 5))
        path = dict(start_nm=-one, end_nm=one, rate_nm_s=2*one)
        second = dict(start_nm=one, end_nm=one, rate_nm_s=0*one)
        history = [dict(step=1, front_paths=[path, path]), dict(step=2, front_paths=[second, second])]
        row = dict(pulse_steps=1, duration_s=2., history=history)
        run = dict(axis="thermal_layers", counts=[1, 1, 1, 1], depth=3, rows=dict(base=row))
        a, b = study(run)["rows"]["base"]["intervals"]
        self.assertGreater(a["baseline"]["lower_m2"], 0.)
        self.assertEqual(b["perturbed"]["upper_m2"], 0.)
        second["start_nm"] = one*2
        with self.assertRaisesRegex(ValueError, "discontinuous"):
            study(run)
        del history[0]["front_paths"]
        with self.assertRaisesRegex(ValueError, "rerun"):
            study(run)

    def test_linear_area_fractions(self):
        from benchmarks.fixture_front_motion import _positive
        values = np.array([[0., 0., 0.], [0., 0., 1.], [-1., 0., 1.], [-1., -1., 1.], [-1., 1., 1.]])
        np.testing.assert_allclose(_positive(values), [0., 1., .5, .25, .75])
        start = np.tile(np.linspace(-.25, .75, 3)[:, None], (1, 5))
        path = dict(start_nm=start, end_nm=start-.5, rate_nm_s=np.full_like(start, -.25))
        r = swept(path, 2., 0, clip=True)
        for end in ("lower", "upper"):
            self.assertAlmostEqual(r["clipped_"+end+"_m2"], .5*.002*.008, 18)

    def test_curved_moving_boundary(self):
        # x^2 > threshold, threshold changes from 0.04 to 0.36
        start = np.tile(np.linspace(0., 1., 3)[:, None]**2-.04, (1, 5))
        path = dict(start_nm=start, end_nm=start-.32, rate_nm_s=np.full_like(start, -.32))
        exact = .4*.002*.008
        row = swept(path, 1., 5, clip=True)
        self.assertLess(row["clipped_lower_m2"], exact)
        self.assertGreater(row["clipped_upper_m2"], exact)
        self.assertLess(row["clipped_upper_m2"]-row["clipped_lower_m2"],
                        .1*(row["upper_m2"]-row["lower_m2"]))

    def test_paired_refinement(self):
        from benchmarks.fixture_front_motion import _pair
        x = np.tile(np.linspace(0., 1., 3)[:, None]**2-.04, (1, 5))
        def path(change):
            return dict(start_nm=x, end_nm=x-change, rate_nm_s=np.full_like(x, -change))
        a, b = path(.05), path(.32)
        forward = _pair([a, b], 1., 0, True, 5, 0.)
        reverse = _pair([b, a], 1., 0, True, 5, 0.)
        self.assertEqual(forward["sign"], 1)
        self.assertEqual(reverse["sign"], -1)
        self.assertGreater(forward["final_depth"], 0)
        self.assertLess(forward["final_depth"], 5)
        self.assertLess(forward["difference_m2"][0], .3*.002*.008)
        self.assertGreater(forward["difference_m2"][1], .3*.002*.008)
        self.assertIsNone(_pair([a, b], 1., 0, True, 5, .4*.002*.008)["sign"])
        with self.assertRaises(ValueError):
            study({}, 2, max_depth=3)
        with self.assertRaises(ValueError):
            study({}, 2, clip=True, max_depth=1)

    def test_terminal_restriction(self):
        from benchmarks.fixture_front_motion import tail
        one = np.ones((3, 5))
        path = dict(start_nm=-one, end_nm=-one, rate_nm_s=3*one)
        part = tail(path, 2., .5)
        np.testing.assert_array_equal(part["start_nm"], .125*one)
        np.testing.assert_array_equal(part["rate_nm_s"], -1.5*one)
        self.assertAlmostEqual(swept(part, .5, 0)["lower_m2"], .002*.008)
        row = dict(pulse_steps=1, duration_s=4.,
                   history=[dict(step=i, front_paths=[path, path]) for i in (1, 2)])
        run = dict(axis="thermal_layers", counts=[1, 1, 1, 1], depth=3, rows=dict(base=row))
        result, = study(run, terminal_s=.5)["rows"]["base"]["intervals"]
        self.assertEqual([result["step"], result["start_s"], result["end_s"]], [2, 3.5, 4.])
        with self.assertRaises(ValueError):
            study(run, terminal_s=3.)
        with self.assertRaises(ValueError):
            tail(path, 2., 0.)
