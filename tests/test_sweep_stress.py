"""Independent stress checks with phase-shifted harmonic loads."""
import unittest

import numpy as np

from os_physics import examples
from os_physics.base_response import sparse_sweep, sweep


class SweepStress(unittest.TestCase):
    def setUp(self):
        self.case = examples.load("analysis/base_sweep")
        self.case.update(stress_cells=[0], base_m_s2=[0, 0, 0])

    def test_rotating_force(self):
        self.case.update(drive_Hz=[2., 10., 20.], nodal_loads=dict(
            nodes=[3], forces_N=[[1, 0, 0]], forces_imag_N=[[0, -1, 0]]))
        w = 2*np.pi*np.array(self.case["drive_Hz"])
        shear = 480000/(80000-20*w**2+1j*w*56)
        dense = sweep(**self.case)
        del self.case["counts"]
        # Only fixed node 0 saved. The rotating apex is still used for stress.
        sparse = sparse_sweep(**self.case, observe=[0])
        for result in [dense["direct"], *dense["truncations"], sparse["direct"]]:
            row = result["cell_stress"]
            stress = np.array(row["stress_real_Pa"])+1j*np.array(row["stress_imag_Pa"])
            np.testing.assert_allclose(stress[:, 0, 4], -1j*shear)
            np.testing.assert_allclose(stress[:, 0, 5], shear)
            # Circular shear has constant magnitude throughout the cycle.
            vm = np.sqrt(3)*abs(shear)
            np.testing.assert_allclose(row["cycle_peak_Pa"], vm[:, None])
            np.testing.assert_allclose(row["sampled_peak_Pa"], [max(vm)])
            self.assertEqual(row["sampled_peak_Hz"], [10.])

    def test_axial(self):
        self.case["nodal_loads"] = dict(nodes=[3], forces_N=[[0, 0, 2]])
        run = sweep(**self.case)
        low, full = run["truncations"]
        self.assertEqual(low["cell_stress"]["sampled_peak_Pa"], [0.])
        w = 2*np.pi*np.array(self.case["drive_Hz"])
        vm = 960000*abs(2/(240000-20*w**2+1j*w*88))
        for result in (run["direct"], full):
            np.testing.assert_allclose(result["cell_stress"]["cycle_peak_Pa"], vm[:, None])
            self.assertAlmostEqual(result["cell_stress"]["cycle_peak_Pa"][0][0], 8.)
