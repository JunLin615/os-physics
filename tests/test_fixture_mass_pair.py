import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.fixture_increment import propagate
from benchmarks.fixture_initial_dual import pulls
from benchmarks.fixture_mass_pair import check, defects, terms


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

    def test_distinct_defects(self):
        mass = csr_matrix(np.diag([2., 1.]))
        k = csr_matrix([[3., 1.], [1., 4.]])
        dampings = [.1*k, .1*k+.2*mass]
        gate, probe = (.23, .68), np.array([1., -2.])
        common = [np.array([.3, i]) for i in range(4)]
        pairs = [(np.array([i, 1.]), np.array([-i, 3.])) for i in range(4)]
        histories, means = [], []
        for j, d in enumerate(dampings):
            motion = []
            frames = [(k, d, a+b[j]) for a, b in zip(common, pairs)]
            errors = [(np.array([.13, j]), np.array([-.01*i, .02]), np.array([.03, .01*j]))
                      for i in range(4)]
            out = propagate(mass, frames, np.zeros(2), probe, .2, gate,
                            defects=errors, motion=motion)
            history = [(np.array([1., -.5]), np.zeros(2), np.zeros(2))]
            for (u, v), (_, _, f), (r, _, _) in zip(motion[1:], frames, errors, strict=True):
                a = np.linalg.solve(mass.toarray(), f+r-k @ u-d @ v)
                history.append((u+history[0][0], v, a))
            histories.append(history)
            means.append(out["windows"])
        result = defects(mass, k, dampings, histories, {"common": common}, {"change": pairs},
                         probe, .2, gate)
        for name in ("balance", "velocity", "displacement"):
            expected = means[1][name]["mean_nrad"]-means[0][name]["mean_nrad"]
            self.assertAlmostEqual(result[name], expected, places=14)

    def test_invalid(self):
        for kw in (dict(steps=[]), dict(steps=[1.2]), dict(beta=np.inf), dict(beta=-1.)):
            with self.assertRaises(ValueError):
                check(**kw)
