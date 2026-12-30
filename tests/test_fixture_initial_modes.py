import unittest

import numpy as np
from scipy.sparse import csr_matrix, diags

from benchmarks.fixture_initial_modes import project, propagate


class InitialModes(unittest.TestCase):
    def test_mass_projection_and_cluster(self):
        # Non-diagonal mass, eigenpairs (1,[1,0]), (2,[1,-2]), (2,[0,0,1]).
        mass = np.array([[2., 1., 0.], [1., 2., 0.], [0., 0., 1.]])
        stiffness = np.array([[2., 1., 0.], [1., 3.5, 0.], [0., 0., 2.]])
        first, second = project(stiffness, mass, np.array([1., 2., 4.]), [1, 2])
        np.testing.assert_allclose(first[1], [2., 0., 0.], atol=1.e-14)
        self.assertAlmostEqual(first[2]["omitted_mass_norm_sq_kg_m2"], 22.)
        self.assertAlmostEqual(first[2]["cross_kg_m2"], 0.)
        self.assertIsNone(second[1])
        self.assertIn("unresolved", second[2])
        for counts in ([], [0], [3], [1, 1]):
            with self.assertRaises(ValueError):
                list(project(stiffness, mass, np.ones(3), counts))

    def test_first_step_zero_initial_acceleration(self):
        state = dict(free=np.arange(2), probe_dofs=[0, 1], initial=np.zeros(2),
                     B=csr_matrix((0, 2)), gaps=np.array([]), bilateral=np.array([], bool),
                     springs=np.array([]), active=np.array([], bool), force=np.zeros(2),
                     bulk=diags([4., 4.], format="csr"), volume=diags([1/2700.]*2, format="csr"))
        first, second = propagate(state, [8.e-12, 0.], .5, 1, 0., 0.)
        self.assertAlmostEqual(first["tilt_nrad"], 1.)
        self.assertAlmostEqual(second["tilt_nrad"], .8)
        self.assertAlmostEqual(second["tilt_rate_nrad_s"], -.8)
