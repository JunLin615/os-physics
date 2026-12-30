from fractions import Fraction
import unittest
from unittest.mock import patch

from benchmarks.panel_jitter import study
from benchmarks.panel_switch_bins import relaxation


class Jitter(unittest.TestCase):
    def test_extrema(self):
        # At unit gains, possible pulses span [3-2, 4-1].
        def row(start, stop):
            return dict(step_K=[start], delayed_K=[[2.5], [2.], [stop]], bias_K=[0., 0.])
        band = dict(row(3., 1.), upper_K=row(4., 2.))
        for fixed in (row(6., 1.), row(3., 2.)):
            result = relaxation(band, fixed, 0, 0, 2, 0., 0.)
            self.assertEqual(result["relaxed_gap_K"], [2., 2.] if fixed["step_K"] == [6.] else [0., 0.])
        with self.assertRaises(ValueError):
            relaxation(dict(band, upper_K=row(2.5, 1.)), band, 0, 0, 2, 0., 0.)

    @patch("benchmarks.panel_jitter.direct_rise", side_effect=lambda fit, t: t/fit["lag_s"])
    def test_common_endpoints(self, _):
        # Opposite drift endpoints give identical steps on all readings.
        fits = [dict(joint=dict(feasible=True, bias_K=[0., 0.]), lag_s=t) for t in (2., 4.)]
        args = fits, ["model_0", "model_1"], [1., 3., 5.], [[1., 2.], [1., 2.]], 4.
        self.assertTrue(study(*args)["relaxation"]["separated"])
        result = study(*args, lag=1., jitter=.5)
        self.assertFalse(result["relaxation"]["separated"])
        matches = [r for r in result["endpoint_checks"] if r.get("overlap_at_cap")]
        self.assertTrue(matches)
        for row in matches:
            self.assertEqual(row["lag_s"], [3., 3.])
            self.assertEqual(row["off_s"][0], row["off_s"][1])
            self.assertTrue(all(abs(Fraction(d)) <= 2*Fraction(.00025)
                                for d in row["rational"]["difference_K"]))
        with self.assertRaises(ValueError):
            study(*args, jitter=3.)

    @patch("benchmarks.panel_jitter.direct_rise", side_effect=lambda fit, t: t)
    def test_interior_cutoffs_only(self, _):
        # Unit power gives min(t, off). A 0.5 K offset cannot be
        # masked by endpoint cutoff differences of zero or one second.
        fits = [dict(joint=dict(feasible=True, bias_K=[b, b]), lag_s=0.) for b in (0., .5)]
        args = fits, ["model_0", "model_1"], [3., 4., 5.], [[.1, .2], [.1, .2]], 2.
        original = study(*args, jitter=.5, relative=0.)
        result = study(*args, jitter=.5, relative=0., interior_s=[2.25, 1.75, 2.25])
        for key in original:
            self.assertEqual(original[key], result[key])
        self.assertEqual(result["interior_s"], [1.75, 2.25])
        self.assertEqual(len(result["interior_checks"]), 48)
        self.assertFalse(any(r.get("overlap_at_cap") for r in result["endpoint_checks"]))
        hits = [r for r in result["interior_checks"] if r.get("overlap_at_cap")]
        self.assertEqual(len(hits), 4)
        for row in hits:
            self.assertEqual(row["off_s"], [2.25, 1.75])
        with self.assertRaises(ValueError):
            study(*args, jitter=.5, interior_s=[1.5])
