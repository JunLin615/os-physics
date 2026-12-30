import unittest

import numpy as np

from benchmarks.base_factor import sensors
from benchmarks.base_edge import Elastic, edges, real, split, study, support, taylor


class EdgeCheck(unittest.TestCase):
    def test_linear_and_quadratic(self):
        n = 3
        rows, weights = edges(n)
        self.assertAlmostEqual(rows["half_minus"]["coverage"], .5)
        self.assertAlmostEqual(rows["half_plus"]["coverage"], .5)
        u = np.zeros(Elastic(n).shape, dtype=real)
        # Millimetres from midline. Divide by chord conversion (5/m).
        y = np.linspace(-50., 50., 2*n+1)[:, None]
        u[2, -1] = (y+y*y)/5
        parts = split(weights @ u.ravel())
        # Mean of y² across a width w is center²+w²/12.
        self.assertAlmostEqual(parts["width"]["even_rad"], (100-400)/12)
        self.assertAlmostEqual(parts["width"]["odd_rad"], 0.)
        self.assertAlmostEqual(parts["centroid"]["even_rad"], 45**2-40**2)
        self.assertAlmostEqual(parts["centroid"]["odd_rad"], 5.)
        for key in parts["combined"]:
            self.assertAlmostEqual(parts["combined"][key],
                                   parts["width"][key]+parts["centroid"][key])

    def test_single_cell_identity(self):
        # For n<=4 all four patches occupy one Q2 cell in y. The
        # same extrapolation across a cell boundary need not hold.
        for n in (3, 4, 5):
            rows, weights = sensors(n)
            previous = dict(zip(rows, weights))
            edge = previous["edge"]
            predicted = 2*edge-previous["y"]-previous["half"]
            _, paired = edges(n)
            error = abs(predicted-(paired[2]-paired[0])).max()
            if n <= 4:
                self.assertLess(error, 1e-13)
            else:
                self.assertGreater(error, 1e-3)

    @unittest.skipUnless(np.finfo(real).nmant > 52, "extended precision required")
    def test_odd_excitation(self):
        z = (.075, .095)
        result = study(1, z)
        self.assertGreater(abs(result['differences']['combined']['odd_rad']), 1e-12)
        action = Elastic(1)
        _, weights = edges(1, z)
        _, _, times, drive, tau = support(1)
        drive[:, [0, 2]] = 0.
        a, b = taylor(action, action.base, weights, times, drive, 216.83874299135, tau,
                      result["samples_s"], .0001, 24)
        for name, row in split(a-b).items():
            target = result["differences"][name]
            self.assertLess(abs(row["plus_rad"]-target["odd_rad"]), 1e-18)
            self.assertLess(abs(row["even_rad"]), 1e-18)
            self.assertLess(abs(result["step_changes"][name]["plus_rad"]), 1e-18)
