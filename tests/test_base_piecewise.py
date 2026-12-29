import unittest

import numpy as np
from scipy.integrate import quad

from benchmarks.base_piecewise import audit
from benchmarks.base_rectangle import audit as rectangle


class SegmentedClock(unittest.TestCase):
    def test_delay_changes_decision(self):
        case = dict(delay_s=.006, limit=12e-6)
        self.assertEqual(audit([], **case)["decision"], "within")
        out = audit([.02, .03, .05], **case)
        self.assertEqual(out["decision"], "unresolved")
        self.assertGreater(out["full"]["max"]["strain"], case["limit"])
        self.assertLess(out["full"]["min"]["strain"], case["limit"])
        self.assertLess(out["full"]["enclosure"][1], out["separate_sum"][1])

        # Integrate the clock from time zero, then synchronize at 30 ms.
        for point in (out["full"]["max"], out["full"]["min"],
                      dict(offset_s=.000237, rates_ppm=[140., -1000., 612., 55.])):
            def drift(t):
                rates = point["rates_ppm"]
                return quad(lambda x: rates[np.searchsorted(out["cuts_s"], x)]*1e-6,
                            0., t, points=out["cuts_s"])[0]

            total = 0.
            for delay, tau, sign in ((0., .005, -1), (.006, .012, 1)):
                for nominal in (.01, .03, .05):
                    t = nominal+delay
                    end = t+point["offset_s"]+drift(t)-drift(.03)

                    def kernel(s):
                        raw = sum(-1.25*(1-np.cos(np.sqrt(w2)*s))/w2 for w2 in (4000., 12000.))
                        return np.exp((s-end)/tau)*raw/tau

                    total += sign*quad(kernel, 0., end, epsabs=1e-15)[0]/3
            low, high = out["full"]["enclosure"]
            self.assertTrue(low <= total <= high)
            if "strain" in point:
                self.assertAlmostEqual(total, point["strain"], places=15)

    def test_affine_limit(self):
        for label in ("shear", "omitted", "full"):
            one = audit([])[label]
            previous = rectangle()[label]
            for name in ("min", "max"):
                self.assertTrue(one["enclosure"][0] <= previous[name]["strain"] <= one["enclosure"][1])
            np.testing.assert_allclose(audit(ppm=0)[label]["enclosure"],
                                       rectangle(ppm=0)[label]["enclosure"])

    def test_invalid_clock(self):
        for args in (dict(cuts_s=[.04, .02]), dict(cuts_s=[.01, .01]),
                     dict(cuts_s=[np.nan]), dict(offset_s=.01), dict(ppm=1e6),
                     dict(panels=0), dict(delay_s=.05)):
            with self.assertRaises(ValueError):
                audit(**args)
