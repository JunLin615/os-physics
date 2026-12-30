from itertools import product
import json
from pathlib import Path
import unittest

import numpy as np

from benchmarks.fin_clock_domain import Filter, compare
from benchmarks.fin_joint_clock import channel
from benchmarks.fin_ramps import integrate


class ClockDomain(unittest.TestCase):
    def test_translation_and_affine_remainder(self):
        path = Path(__file__).parents[1]/"examples/fin_channels.json"
        run = json.loads(path.read_text())["runs"][1]
        c, r = np.array([.12, 20., 0.]), np.array([.02, 20., .5])
        for span in (0, 1):
            port = 13.+8.j
            filt = Filter(run, 1, span, port)
            z, jac, change, error = filt.evaluate(c, r)
            for signs in product((-1, 1), repeat=3):
                point = c+r*signs
                actual = filt.evaluate(point, np.zeros(3))[0]
                self.assertTrue(np.all(abs(actual-z) <= change+1e-7))
                self.assertTrue(np.all(abs(actual-z-jac@(point-c)) <= error+1e-7))
            direct = integrate(run["frequency_Hz"], *channel(run, 1, span, *point),
                               .0005*port)
            np.testing.assert_allclose(actual.real, 1e6*direct, atol=1e-6, rtol=0)

    def test_split_clocks(self):
        row = compare()
        self.assertEqual(row["pending"], 0)
        self.assertGreater(row["smallest_excluded_lp_uK"], 1.)
        volume = sum(np.prod(leaf["half_width"]) for leaf in row["leaves"])
        self.assertAlmostEqual(volume, np.prod(row["half_width"]))
        self.assertTrue(1. < row["best"]["residual_uK"] < 1.06)

    def test_compatible_clocks_off_grid(self):
        row = compare(clocks=((.114, 13), (.114, 13)))
        self.assertLess(row["best"]["residual_uK"], 1.)
        self.assertGreater(row["pending"], 0)
