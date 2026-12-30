import json
import math
from pathlib import Path
import unittest

import numpy as np

from benchmarks.shoe_partner_power import study, support


class ContinuousPower(unittest.TestCase):
    def test_decay(self):
        for cap in (1, 1.1, 2, 2.7, 100):
            bounds, w = support([[1., 3.]], np.array([-1., 0.]), cap, 64)
            self.assertLessEqual(w.max(), cap)
            self.assertGreaterEqual(w.min(), 0.)
            np.testing.assert_allclose(w.mean(axis=-1), 1.)
            mean = 1-math.exp(-1)
            exact = [mean-cap*(math.exp(-1+1/cap)-math.exp(-1)),
                     cap*(1-math.exp(-1/cap))-mean]
            for value, (lo, hi) in zip(exact, bounds[:, 0]):
                self.assertLessEqual(lo, value+1e-14)
                self.assertGreaterEqual(hi, value-1e-14)
                self.assertLess(hi-lo, .012)
        for cap in (True, .99, math.inf):
            with self.assertRaises(ValueError):
                support([[1.]], np.array([-1.]), cap, 8)

    def test_interior_peak(self):
        # exp(-x)-exp(-2x) reaches its peak at log(2).
        bounds, shapes = support([[1., -1.]], np.array([-1., -2.]), 4, 128)
        start = math.log1p(math.exp(-.25))
        def primitive(x):
            return -math.exp(-x)+.5*math.exp(-2*x)
        exact = 4*(primitive(start+.25)-primitive(start))-primitive(1)+primitive(0)
        lo, hi = bounds[1, 0]
        self.assertLess(lo, exact)
        self.assertGreater(hi, exact)
        self.assertLess(hi-lo, 5e-5)
        self.assertEqual(shapes[1, 0, 0], 0.)
        self.assertEqual(shapes[1, 0, -1], 0.)

    def test_motion(self):
        path = Path(__file__).resolve().parents[1]/"benchmarks/data/shoe_partner_reset.json"
        rows = json.loads(path.read_text())["corrected"]
        for r in rows:
            r["cell_means_K"] = [0.]*12
            r["platen"]["nu"] = .25
        result = study(rows, bins=2, allocation=1, depth=(1, 1), plane=1,
                       plate_plane=1, strip_order=1, cap=2.5)
        for row in result["saves"]:
            self.assertAlmostEqual(row["maximum_N"][0], row["forward_N"], delta=1e-14)
            self.assertLessEqual(row["maximum_N"][0], row["maximum_N"][1])
            np.testing.assert_allclose(np.mean(row["power_ratios"], axis=1), 1.)
        self.assertGreater(result["saves"][-1]["forward_N"], 1e-12)

    def test_continuous_threshold(self):
        audit = []
        bounds, _ = support([[1.], [-2.]], np.array([-3.]), 2., 16, audit=audit)
        self.assertTrue(np.all(audit))
        np.testing.assert_array_equal(bounds[..., 0], bounds[..., 1])
        # The middle peak is not resolved by sorting averages alone.
        audit = []
        support([[1., -1.]], np.array([-1., -2.]), 4., 8, audit=audit)
        self.assertFalse(audit[1][0])
        # A partially filled panel is not a threshold witness.
        audit = []
        support([[1.]], np.array([-3.]), 2.5, 16, audit=audit)
        self.assertFalse(np.any(audit))

    def test_contact_substeps_share_one_energy(self):
        from benchmarks.shoe_partner_power import grouped
        # Equal halves. A first-half impulse sees exp(-2 x) in its own
        # substep and exp(-1) in the second. Fill the entire second half.
        pieces = [(np.array([[1.]]), np.array([-1.])),
                  (np.array([[math.exp(-1)]]), np.array([-2.]))]
        limits, shapes = grouped(pieces, 2., 16)
        exact = .5*(1-math.exp(-1)-math.exp(-1)*(1-math.exp(-2))/2)
        np.testing.assert_allclose(limits[:, 0], exact, rtol=1e-13)
        np.testing.assert_array_equal(shapes[1, 0], [2.]*8+[0.]*8)
        with self.assertRaises(ValueError):
            grouped(pieces, 2., 7)

    def test_two_contacts_per_bin(self):
        path = Path(__file__).resolve().parents[1]/"benchmarks/data/shoe_partner_reset.json"
        rows = json.loads(path.read_text())["corrected"]
        for r in rows:
            r["cell_means_K"] = [0.]*12
            r["platen"]["nu"] = .25
        result = study(rows, bins=2, allocation=1, depth=(1, 1), plane=1,
                       plate_plane=1, strip_order=1, cap=2., contact_steps=2)
        for row in result["saves"]:
            self.assertAlmostEqual(row["maximum_N"][0], row["forward_N"], delta=1e-14)
            self.assertGreater(row["forward_N"], 1e-10)
            self.assertEqual(len(row["power_ratios"]), row["save"])
