from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.base_probe_bins import fractions, split
from benchmarks.base_probe_wave_audit import rational
from os_physics.base_probe_bins import projected_lower


class ResponseFractions(unittest.TestCase):
    def test_linear_field(self):
        # On [0,1], density 2 fills [0,.3] and [.5,.7] with
        # the largest allowed left mass .6. Integrate x directly.
        points = rational(np.array([[[-24, -4], [24, -4], [24, 4]],
                                    [[-24, -4], [24, 4], [-24, 4]]]))
        trial = [dict(mass="1/2", corners_mm=tri.astype(str).tolist()) for tri in points]
        self.assertEqual(fractions(trial, 3), [Q(1, 3)]*3)
        scores = (points[:, :, 0]+24)/48
        bins = [[(a, basis @ scores[i]) for a, i, basis in group] for group in split(points, 2)]
        for bounds, truth in [((0, 1), Q(1, 4)), ((Q(2, 5), Q(3, 5)), Q(33, 100)),
                              ((Q(1, 2), Q(1, 2)), Q(3, 8))]:
            result = projected_lower(bins, [bounds]*2, 2)
            self.assertLessEqual(result, truth)
            self.assertLess(truth-result, Q(1, 10**12))

    def test_mass_closure_and_flat_field(self):
        bins = [[(Q(1, 4), [v]*3)] for v in (-4, 0, 3, 4)]
        self.assertEqual(projected_lower(bins, [(0, Q(1, 3))]*4, 2), Q(-1, 3))
        with self.assertRaisesRegex(ValueError, "inconsistent"):
            projected_lower(bins, [(0, Q(1, 5))]*4, 2)
        with self.assertRaisesRegex(ValueError, "inconsistent"):
            projected_lower(bins, [(0, 1)]*3+[(Q(3, 4), 1)], 2)
        with self.assertRaisesRegex(ValueError, "partition"):
            projected_lower(bins[:-1], [(0, 1)]*3, 2)


class ConstrainedTrial(unittest.TestCase):
    def test_bin_repair(self):
        from os_physics.base_probe_bins import _bin_constraints
        areas = [Q(1, 4)]*4
        bins = [([0, 2], Q(2, 5), Q(3, 5)), ([1, 3], Q(2, 5), Q(3, 5))]
        _, _, repair = _bin_constraints(bins, areas, [Q(1, 2)]*4)
        weights = repair(np.array([.6, .01, .7, -.1]))
        self.assertEqual(sum(weights), 1)
        self.assertEqual(weights[0]+weights[2], Q(3, 5))
        self.assertTrue(all(0 <= w <= Q(1, 2) for w in weights))
        with self.assertRaises(ValueError):
            _bin_constraints([bins[0], bins[0]], areas, areas)

    def test_two_bins_compete_for_centroid(self):
        from os_physics.base_probe_vector import _trial
        x = np.array([0., .25, .5, .75])
        areas = [Q(1, 4)]*4
        bins = [([0, 1], Q(2, 5), Q(3, 5)), ([2, 3], Q(2, 5), Q(3, 5))]
        # Optimal mass .5, .1, .4, 0. Mean .225, inside the radius.
        result = _trial(x[:, None, None], areas, Q(2), 20, (x-.375)[:, None], .2, bins=bins)
        self.assertAlmostEqual(result[0], .225)
        self.assertEqual(sum(result[1]), 1)
        self.assertLessEqual(sum(result[1][:2]), Q(3, 5))
