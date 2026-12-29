from importlib.util import find_spec
from unittest import TestCase, skipUnless

import numpy as np

from benchmarks.offset_mirror import offset


@skipUnless(find_spec("skfem"), "optional reference needs scikit-fem")
class HexHeat(TestCase):
    def test_interval_moments(self):
        from benchmarks.pulse_hex import weights
        nodes = np.linspace(0., .01, 5)
        w = weights(nodes, .006, .006)
        self.assertAlmostEqual(w.sum(), 1.)
        self.assertAlmostEqual(w @ nodes, .006)
        with self.assertRaises(ValueError):
            weights(nodes, .008, .006)

    def test_reflection_and_cooling(self):
        from benchmarks.pulse_hex import pulse
        fields = []
        for bias in (-.001, .001):
            model = offset(2, bias, steps=1)["thermal"]
            ref = pulse(model, 2, 2)
            self.assertLess(max(map(abs, ref["imbalance_J"])), 1e-11)
            fields.append(np.array(ref["temperature_K"]))
        a, b = fields
        np.testing.assert_allclose(a, b[:, :, ::-1], atol=1e-10, rtol=0)
        self.assertGreater(b[1, -1, -1, 1], b[1, -1, 0, 1])
        self.assertGreater(b[1].max(), b[2].max())

    def test_stationary_ramp(self):
        from benchmarks.pulse_hex import pulse
        t = offset(2, 0., steps=1)["thermal"]
        t["conductivity_W_mK"] = dict(A=50., B=50.)
        t["conductivity_law"]["slope_W_mK2"] = dict(A=0., B=0.)
        t["absorption"]["cell_edges_m"][1][1] = .01
        t["power_scale"] = [1, 1]
        t["radiation"]["heater"]["emissivity"] = 0.
        t["thermal_baths"]["heater"]["h_W_m2K"] = 0.
        field = np.array(pulse(t, 2, 2)["temperature_K"])
        np.testing.assert_allclose(field[-1], field[0], rtol=0, atol=1e-11)
