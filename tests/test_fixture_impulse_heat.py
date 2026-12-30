import unittest

import numpy as np

from benchmarks.fixture_impulse_heat import heat
from benchmarks.fixture_transfer import SIZE, mesh


class Heat(unittest.TestCase):
    x, y = np.meshgrid(np.linspace(0, 1, 3), np.linspace(0, 1, 5), indexing="ij")
    unit = np.ones_like(x)
    scale = .4*1.e3*SIZE[0]*SIZE[1]/10
    counts = (20, 4, 1)
    coords = np.asarray(mesh(counts, SIZE, "bench")["nodes_m"])

    def test_linear_temperature_and_quadratic_penetration(self):
        theta = (self.coords[:, 0]-.018)/.002
        # Integral of (x²+y) times x on the unit square = 1/2.
        grid = self.x**2+self.y
        row = heat(grid, grid, self.unit*0., theta, 3*theta, self.counts, 1., 0)
        for key in ("lower_J", "upper_J"):
            self.assertAlmostEqual(row[key], self.scale)

    def test_signed_bath_and_hidden_pulse(self):
        theta = np.ones(len(self.coords))
        # Symmetric compression pulse integrates to 1/3, affine bath excess averages -1/2.
        row = heat(-3*self.unit, -3*self.unit, 16*self.unit, theta, -2*theta,
                   self.counts, 1., 2)
        for key in ("lower_J", "upper_J"):
            self.assertAlmostEqual(row[key], -self.scale/6)

    def test_sweep(self):
        # Integral of max(x-s,0)*(y-.25) on [0,1]^3 = 1/24.
        theta = self.coords[:, 1]/SIZE[1]-.25
        for depth in (0, 3):
            row = heat(self.x, self.x-1., -self.unit, theta, theta, self.counts, 1., depth)
            self.assertLess(row["lower_J"], self.scale/24)
            self.assertGreater(row["upper_J"], self.scale/24)
        self.assertLess(row["upper_J"]-row["lower_J"], self.scale*.001)

    def test_live_heat(self):
        from benchmarks.fixture_live import study, transient
        run = study("P1", trilinear=True, depth=0, include_temperature=True)
        result = transient(run, 2, 6.e-6, density=2700., heat_depth=3)
        total = result["shoe_heat"]
        energy = sum(x["outgoing_W"]-x["incoming_W"] for x in result["history"][1:])*3.e-6
        self.assertAlmostEqual(total["endpoint_J"], energy, 18)
        self.assertLess(total["lower_J"], total["upper_J"])
        with self.assertRaises(ValueError):
            transient(run, 1, density=2700., heat_depth=2, frozen=True)
