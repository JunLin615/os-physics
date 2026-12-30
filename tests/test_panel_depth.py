import unittest

import numpy as np

from benchmarks.panel_bead import request
from benchmarks.panel_bending import influence, virtual_load
from benchmarks.panel_depth import compare, mechanical, temperatures
from os_physics.project import run


class Depth(unittest.TestCase):
    def test_registered_reduction(self):
        for n in (2, 4):
            data = run(request(n, 10000., 0.), "import_loads")
            case = data["case"]
            x = np.array(case["structure"]["nodes_m"])
            d = x[:, 0]**2*x[:, 1]-.01*x[:, 1]
            expected = influence(virtual_load(case)) @ d
            x1 = .01*(1-np.linspace(1., 0., n+1)**2)
            y = np.linspace(0., .01, n+1)
            self.assertAlmostEqual(expected, (mechanical(n, 1)*np.outer(x1**2-.01, y)).sum(),
                                   delta=1e-19)

    def test_same_field(self):
        t = temperatures(4, 8, True)
        np.testing.assert_array_equal(t[0], 0.)
        a, b = [compare(4, d, 4, 8, True) for d in (1, 2)]
        self.assertEqual(a["max_sample_K"], b["max_sample_K"])
        self.assertLess(a["change_rad"][0], -1.e-8)
        with self.assertRaisesRegex(ValueError, "divisible"):
            compare(4, 2, 5, 8, True)
