import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.fixture_increment import propagate
from benchmarks.fixture_mass_return import check, pair


class MassReturn(unittest.TestCase):
    def test_forward_one_load_at_a_time(self):
        mass = csr_matrix(np.diag([2., 1.]))
        k = csr_matrix([[2., -1.], [-1., 3.]])
        frames = [(k+i*mass, .2*k+.1*i*mass) for i in range(4)]
        loads = [(np.array([i, 1.]), np.array([2., -i])) for i in range(4)]
        probe, gate = np.array([3., -1.]), (.31, .71)
        result = pair(mass, k, frames, loads, probe, .25, gate)
        total = 0.
        for i, forces in enumerate(loads):
            for name, force in zip(("damping_nrad", "contact_nrad"), forces):
                path = [(a, b, force if i == j else np.zeros(2)) for j, (a, b) in enumerate(frames)]
                out = propagate(mass, path, np.zeros(2), probe, .25, gate)
                value = out["windows"]["combined"]["mean_nrad"]
                self.assertAlmostEqual(value, result["rows"][i][name])
                total += value
        self.assertAlmostEqual(total, result["combined_nrad"])
        self.assertEqual(result["rows"][-1]["damping_nrad"], 0.)

    def test_invalid_settings(self):
        for kw in (dict(steps=()), dict(beta=-1.), dict(alpha=np.inf)):
            with self.assertRaises(ValueError):
                check(**kw)
