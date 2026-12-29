import unittest
from itertools import combinations

import numpy as np

from benchmarks.fixture_flux import _brick, _tetra
from benchmarks.fixture_local import stress_path
from benchmarks.fixture_transfer import SIZE


class Spread(unittest.TestCase):
    def test_polynomial(self):
        counts = (2, 1, 1)
        xyz = _brick(counts, 3)[0]
        temp = np.prod(xyz/SIZE, axis=1)**2
        path = stress_path([np.zeros(3), SIZE], "Q2", counts, temp,
                           dict(displacement_m=np.zeros_like(xyz)))
        # Diagonal hydrostatic stress proportional to t^6 - .002 t^12.
        moment = 1/13-.004/19+.002**2/25
        variance = moment-(1/7-.002/13)**2
        for name, value in (("std", variance), ("rms", moment)):
            np.testing.assert_allclose(path[name+"_stress_Pa"], 2.8e6*np.sqrt(value)*np.eye(3),
                                       atol=1e-8, rtol=1e-13)

    def test_jump(self):
        counts = (1, 1, 1)
        xyz = _tetra(counts, 3)[0]
        edges = list(combinations(range(len(xyz)), 2))
        def u(x):
            return np.min((x/SIZE)[:, [0, 2]], axis=1)[:, None]*[SIZE[0]*1e-6, 0., 0.]
        motion = dict(displacement_m=u(xyz), mid_edges=edges,
                      mid_displacement_m=u(xyz[edges].mean(axis=1)))
        # du_x/dx drops from 1 ppm to zero halfway through.
        line = [[0., .75, .5], [1., .75, .5]]*SIZE
        for segment in (line, line[::-1]):
            row = stress_path(segment, "P1", counts, np.zeros(len(xyz)), motion)
            self.assertAlmostEqual(row["std_stress_Pa"][0][0], 42000.)
            for cell in row["segments"]:
                self.assertLess(cell["std_stress_Pa"][0][0], 1e-8)
        line[:, 1] = .5*SIZE[1]
        row = stress_path(line, "P1", counts, np.zeros(len(xyz)), motion)
        self.assertNotIn("std_stress_Pa", row)
