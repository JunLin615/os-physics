import json
from pathlib import Path
import unittest

from os_physics import solve


def case(name):
    return json.loads((Path(__file__).parents[1]/"examples"/(name+".json")).read_text())


class Speed(unittest.TestCase):
    def test_clipped_velocity(self):
        # Position samples at 0,1,2. The maximizing velocity is the
        # clipped ramp max(-V,min(V,t-1)) by pairing symmetric times.
        data = case("monitor_bracket")
        data.update(baseline_m=1, acceleration_m_s2=1, shutters=[[[t,t,1]] for t in range(3)],
                    jitter_s=[0]*3, local_error_m=[0]*3, differential_bias_m=0,
                    readings_m=[0]*3, speed_panels=16)
        for v in (0., .125, .3, .5, 1., 2.):
            out = solve(dict(data, speed_m_s=v))
            lo, hi = out["joint_nominal_sup_rad"]
            expected = v-v*v/2 if v < 1 else .5
            self.assertLessEqual(lo, expected)
            self.assertGreaterEqual(hi, expected)
            self.assertLess(hi-lo, .02)
            self.assertEqual(out["interval_rad"], [-hi, hi])

    def test_split_exposure(self):
        data = case("monitor_bracket")
        self.assertGreater(solve(dict(data, speed_panels=8))["interval_rad"][1], 0.)
        limited = dict(data, speed_m_s=2e-7, speed_panels=16)
        r = solve(limited)
        self.assertLess(r["interval_rad"][1], 0.)
        lo, hi = r["joint_nominal_sup_rad"]
        self.assertGreater(lo, .37e-6)
        self.assertLess(hi, .39e-6)

    def test_shared_motion(self):
        data = case("monitor_change")
        a = solve(dict(data, speed_panels=8, speed_m_s=2e-7))
        b = solve(dict(data, speed_panels=8, speed_m_s=2e-7, relative_panels=8))
        self.assertGreaterEqual(b["interval_rad"][0], a["interval_rad"][0])
        c = solve(dict(data, speed_panels=8, acceleration_m_s2=0))
        self.assertEqual(c["joint_nominal_sup_rad"], [0., 0.])
        for bad in (0, True, -1, .5):
            with self.assertRaises(ValueError):
                solve(dict(data, speed_panels=bad))
