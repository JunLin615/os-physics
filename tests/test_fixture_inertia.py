import unittest

import numpy as np
from scipy.sparse import diags

from benchmarks.fixture_feedback import study
from benchmarks.fixture_inertia import check, follow


class FixtureInertia(unittest.TestCase):
    def test_ramp(self):
        # q'' + w² q = w² t from rest.
        w = np.array([2., 5.])
        end = 1-np.sin(w)/w
        errors = []
        for n in (50, 100, 200):
            values = list(follow(diags(w*w), diags([1., 1.]), [np.zeros(2), np.ones(2)], 1., n))
            errors.append(max(abs(values[-1]-end)))
        self.assertLess(errors[-1], 2e-5)
        self.assertAlmostEqual(errors[0]/errors[1], 4, delta=.04)
        self.assertAlmostEqual(errors[1]/errors[2], 4, delta=.04)

    def test_mass_limit(self):
        run = study("P1", trilinear=True, include_temperature=True,
                    heater_W=1e-5, reverse_z=True)
        row = check(run, "consistent", 6e-6, 2, [4], density=1e15)
        self.assertAlmostEqual(row["refinements"][0]["mean_nrad"], row["initial_nrad"], places=7)
        self.assertGreater(abs(row["static_mean_nrad"]-row["initial_nrad"]), 1e-6)
