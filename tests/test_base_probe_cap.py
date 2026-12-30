from fractions import Fraction
import json
from pathlib import Path
import unittest

import numpy as np

from os_physics.base_probe_cap import _support
from os_physics.project import run


class DensityCap(unittest.TestCase):
    def setUp(self):
        self.data = json.loads((Path(__file__).resolve().parents[1]/"studies"/"base_density_fit.json").read_text())
        self.probe = self.data["relative_probes"]["side"]

    def read(self):
        return run(self.data, "base_history")["relative_probes"]["side"]["candidates"][0]["sweep"]

    def test_continuous_strip_and_atom(self):
        triangles = np.array([[0, 1, 2], [0, 2, 3]])
        areas = [Fraction(1, 2)]*2
        # The minimizing density saturates the leftmost strip of width 1/cap.
        for cap in (1., 1.2, 2., 10.):
            low = _support(np.array([0., 1., 1., 0.]), triangles, areas, cap)
            self.assertAlmostEqual(low, .5/cap, places=14)
            atom = _support(np.full(4, -1.), triangles, areas, cap)
            self.assertEqual(atom, -1.)

    def test_mass_reconstruction_and_contrast(self):
        self.probe.update(density_cap=2., density_subdivisions=4)
        row = self.read()
        fit = row["bounded_density_fit"]["retained"]
        self.assertGreater(fit["minimum_peak_m"][0], 22.e-9)
        self.assertLess(fit["minimum_peak_m"][1], 23.21e-9)
        mass = list(map(Fraction, fit["witness"]["triangle_mass"]))
        self.assertEqual(sum(mass), 1)
        triangles = row["density_controls"]["triangles"]
        for j, x in enumerate(mass):
            self.assertTrue(0 <= x <= 2*Fraction(triangles[j//16]["area"])/16)
        # Uniform sensitivity has an independent nominal aperture functional.
        self.probe.update(density_cap=1., density_subdivisions=1)
        uniform = self.read()["bounded_density_fit"]["retained"]
        self.assertGreater(uniform["minimum_peak_m"][0], 36.e-9)
        del self.probe["density_cap"], self.probe["density_subdivisions"], self.probe["delay_knots_s"]
        observed = self.probe.pop("observed_change_m")
        self.probe["windows_s"] = (np.asarray(self.probe["windows_s"])+uniform["delay_s"]).tolist()
        values = np.array(self.read()["controls_m"])
        actual = values[-1, -1]-values[0, 0]-observed
        np.testing.assert_allclose(np.array(uniform["witness"]["residuals_m"])[:, 0], actual,
                                   atol=1.e-18, rtol=0.)

    def test_invalid_and_reduced(self):
        for cap, n in [(.99, 1), (2, 0), (1, True), (np.inf, 2)]:
            self.probe.update(density_cap=cap, density_subdivisions=n)
            with self.assertRaises(ValueError):
                self.read()
        self.data["count"] = 8
        self.probe.update(density_cap=2., density_subdivisions=2, truncation_bound=True)
        row = self.read()["bounded_density_fit"]["all_modes"]
        lo, hi = row["minimum_peak_m"]
        self.assertLess(lo, 23.21e-9)
        self.assertGreater(hi, 22.e-9)
