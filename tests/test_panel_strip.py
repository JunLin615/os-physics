import unittest

import numpy as np

from benchmarks.panel_alarm import case
from benchmarks.panel_strip import duration, step, thermometer
from os_physics.project import run


class Strip(unittest.TestCase):
    def test_affine_field_and_coverage(self):
        data = case(2, True)
        spec = thermometer([.55, .95])
        data["pulse"]["sensor"] = spec
        out = run(data, "import_loads")
        x = np.array(out["case"]["structure"]["nodes_m"])
        weights = np.asarray(out["sensor_weights"])
        self.assertAlmostEqual(sum(weights), 1.)
        np.testing.assert_allclose(weights @ x, [.01, .0075, .005], atol=1e-15)
        for p in spec["nodes_m"]:
            p[1] += .001
        with self.assertRaisesRegex(ValueError, "not covered"):
            run(data, "import_loads")

    def test_step(self):
        for t in (0., .0001, .1, 1.):
            a, err = step(t, [.05, .45])
            b, _ = step(t, [.55, .95])
            self.assertAlmostEqual(a, -b)
            self.assertAlmostEqual(step(t, [0., 1.])[0], 0.)
            reference, tail = step(t, [.05, .45], modes=256)
            self.assertLessEqual(abs(reference-a), err+tail)
        # Uniform flux at steady state gives qL/k independently of the strip.
        self.assertAlmostEqual(step(1e4, [.1, .35], mean_W_m2=370., gradient_W_m3=0.)[0], .37)
        # Before heat diffuses to the back wall, constant-flux half-space limit.
        t = .01
        rise, err = step(t, [0., 1.], mean_W_m2=1e4, gradient_W_m3=0., modes=128)
        self.assertAlmostEqual(rise, 2e3*np.sqrt(1e-5*t/np.pi), places=12)

    def test_crossings(self):
        lo, hi = duration([.55, .95], .5, 128)
        a, b = duration([.55, .95], .5, 256)
        self.assertTrue(.02091 < lo <= a < b <= hi < .02093)
        self.assertLess(b-a, 1e-6)
        with self.assertRaises(ValueError):
            duration([.2, .95], .5, 128)
