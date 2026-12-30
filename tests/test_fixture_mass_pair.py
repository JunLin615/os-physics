import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.fixture_increment import propagate
from benchmarks.fixture_initial_dual import pulls
from benchmarks.fixture_mass_pair import check, terms


class PairedExposure(unittest.TestCase):
    def test_direct_paths(self):
        mass = csr_matrix(np.diag([1., 2.]))
        k = csr_matrix([[4., -1.], [-1., 2.]])
        gate, probe = (.12, .71), np.array([1., -2.])
        shared = [np.array([i, 2.]) for i in range(5)]
        pairs = [(np.array([i-1., 1.]), np.array([-i, i+1.])) for i in range(5)]
        weights = [{}, {}]
        outputs = []
        for j, w in enumerate(weights):
            d = .1*k+j*.3*mass
            pulls(mass, k, d, probe, .2, 5, gate, load_weights=w)
            frames = [(k, d, f+pair[j]) for f, pair in zip(shared, pairs)]
            run = propagate(mass, frames, np.zeros(2), probe, .2, gate)
            outputs.append(run["windows"]["combined"]["mean_nrad"])
        values = terms(weights, {"common": shared}, {"change": pairs})
        self.assertAlmostEqual(sum(values.values()), outputs[1]-outputs[0], places=14)
        with self.assertRaises(ValueError):
            terms(weights, {"common": shared[:-1]}, {})

    def test_invalid(self):
        for kw in (dict(steps=[]), dict(steps=[1.2]), dict(beta=np.inf), dict(beta=-1.)):
            with self.assertRaises(ValueError):
                check(**kw)
