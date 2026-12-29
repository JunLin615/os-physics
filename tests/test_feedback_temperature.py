import unittest

import numpy as np

from benchmarks.feedback_phase import reflection
from benchmarks.feedback_temperature import sweep


class Calibration(unittest.TestCase):
    def setUp(self):
        self.layer = dict(n=1.5, thickness_nm=100., dn_dK=.0001, expansion_per_K=1e-5)
        self.args = (np.array([.4, .6]), np.eye(3)[:2], np.array([0., .3]),
                     np.array([1., -2.]), self.layer, 600.)

    def test_common(self):
        row = sweep(*self.args, [0]*3, [.1]*3)
        np.testing.assert_allclose(row["sample_shift_rad"], np.arctan([-.1, .1]))
        self.assertLess(row["shift_range_rad"][0], -np.arctan(.1))

    def test_chords(self):
        mass, _, shift, dt, _, _ = self.args
        t = [30., -20., 0.]
        g = [.3, -.1, 0.]
        row = sweep(*self.args, t, g, panels=11)
        nominal = complex(*row["nominal_r"])
        for k, u in enumerate(np.linspace(-1, 1, 23)[1::2]):
            field = sum(w*np.exp(1j*s)*(1+1j*u*a)*reflection(
                1.5+.0001*h, 100*(1+1e-5*h), 600.) for w, s, a, h in
                zip(mass, shift, g, dt+u*np.array(t[:2])))
            chord = sum(complex(*z) for z in row["mean_r"][k:k+2])/2
            self.assertLess(abs(chord-field), row["chord_error"])
            lo, hi = row["shift_range_rad"]
            self.assertLess(lo, np.angle(field/nominal))
            self.assertGreater(hi, np.angle(field/nominal))

    def test_unresolved(self):
        for temp, r in (([0]*3, .001), ([3000]*3, 5)):
            row = sweep(*self.args, temp, [0]*3, radius=r)
            self.assertIn("unresolved", row)
            self.assertNotIn("shift_range_rad", row)
            self.assertEqual(len(row["mean_r"]), 17)
        with self.assertRaises(ValueError):
            sweep(*self.args, [0]*3, [0]*3, panels=0)
