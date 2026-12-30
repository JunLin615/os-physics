import unittest

import numpy as np

from benchmarks.feedback_roots import brackets, problem, residual
from os_physics.feedback import iterate


class OpticalStarts(unittest.TestCase):
    def test_separate_brackets(self):
        _, beam, law = problem()
        pairs = list(brackets(beam, law, 60))
        self.assertEqual(pairs, [(307., 308.), (310., 311.), (313., 314.)])
        for a, b in pairs:
            self.assertLess(residual(a, beam, law)*residual(b, beam, law), 0.)
        self.assertEqual(len(list(brackets(beam, law, 1))), 1)

    def test_start_is_per_ray(self):
        case, beam, law = problem()
        beam["rays"] *= 2

        class Observed(Exception):
            pass

        def observe(requests):
            indices = [r["stack"]["layers"][0]["n"][0] for r in requests]
            np.testing.assert_allclose(indices, expected)
            raise Observed

        for seed, expected in ((None, [3.5, 3.5]), (310., [3.55, 3.55]),
                               ([310., 330.], [3.55, 3.65])):
            with self.assertRaises(Observed):
                iterate(case, beam, observe, initial_temperature_K=seed, **law)
        for bad in (299., 361., [300.], [[300., 301.]], [300., np.nan]):
            with self.assertRaisesRegex(ValueError, "initial temperature"):
                iterate(case, beam, observe, initial_temperature_K=bad, **law)
