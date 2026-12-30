import unittest

import numpy as np
from scipy.sparse import csr_matrix, eye

from benchmarks.fixture_mass_cut import enclosure
from benchmarks.fixture_mass_static import shift
from benchmarks.fixture_mass_tube import check, controls, propagate


class EquilibriumShift(unittest.TestCase):
    def test_linear_active_solution(self):
        grid = np.ones((3, 5))*1.e-9
        bounds = enclosure(grid, 0)
        k = 1.e6*eye(15, format="csr")
        force = np.full(15, 1.e-5)
        op = dict(trace=eye(15, format="csr"), penetration_m=grid, bulk=k, pads=0.*k,
                  mass=2.e-6*eye(15), residual_N=force, cut_jacobian=csr_matrix(bounds[0]))
        change = np.linalg.solve(k.toarray()+bounds[0], force)
        self.assertGreater((change+grid.ravel()).min(), 0.)
        r = shift(op, controls(grid.shape), bounds)
        energy = np.sqrt(change @ (k @ change))
        self.assertLess(r["elastic_sqrtJ"][0], energy)
        self.assertGreater(r["elastic_sqrtJ"][1], energy)
        self.assertGreater(r["mass_sqrtkg_m"], np.sqrt(change @ (op["mass"] @ change)))
        self.assertGreater(r["energy_sqrtJ"], np.sqrt(change @ force))
        self.assertGreater(r["normal_m"], abs(change).max())
        with self.assertRaises(np.linalg.LinAlgError):
            shift(dict(op, bulk=0.*k), controls(grid.shape), bounds)

    def test_shared_initial_shift(self):
        step = (0., .5, 0., 0., 0.)
        out = propagate(([step], [step]), 1., [(1., 0.)], .2, (0., .5), initial=(.1, .2))
        self.assertAlmostEqual(out["change_speed_error_sqrtkg_m_s"], .02)
        self.assertAlmostEqual(out["required_m"], .205)
        with self.assertRaises(ValueError):
            check(equilibrium=True)

    def test_shear_pads_supply_missing_stiffness(self):
        grid = np.full((3, 5), -1.e-9)
        bounds = enclosure(grid, 0)
        k = 2.e6*eye(15, format="csr")
        op = dict(trace=eye(15, format="csr"), penetration_m=grid, bulk=0.*k, pads=0.*k,
                  horizontal=k, mass=1.e-6*eye(15), residual_N=np.full(15, 1.e-6),
                  cut_jacobian=csr_matrix(bounds[0]))
        row = shift(op, controls(grid.shape), bounds)
        self.assertAlmostEqual(row["energy_sqrtJ"], 1.e-6*np.sqrt(15/2.e6), places=18)
        for args in (dict(pad_ratio=1.), dict(unpin=True, pad_ratio=-1.),
                     dict(unpin=True, equilibrium=True, cut_depth=1)):
            with self.assertRaises(ValueError):
                check(**args)
