"""Undamped pole diagnostics independent of LU pivots and force residuals."""
import json
from pathlib import Path
import unittest

import numpy as np
from scipy.sparse import csr_matrix

from os_physics.base_response import _check_undamped_response, sparse_sweep, sweep


class Pole(unittest.TestCase):
    def setUp(self):
        path = Path(__file__).resolve().parents[1]/"studies/base_sweep.json"
        self.case = json.loads(path.read_text())
        del self.case["counts"]
        self.case["structure"]["materials"][0]["rho_kg_m3"] = 1224.
        self.case["structure"]["fixed"].extend([9, 10])
        # Kzz = 240000 N/m, Mzz = 20.4 kg, base coupling = 51 kg.
        self.hz = np.sqrt(14400000/1224)/(2*np.pi)
        self.case.update(mass_per_s=0., stiffness_s=0., drive_Hz=[self.hz],
                         base_m_s2=[0., 0., 0.], base_imag_m_s2=[0., 0., 1.])

    def test_analytic_pole(self):
        for solve, options in ((sparse_sweep, dict(observe=[3])), (sweep, dict(counts=[1]))):
            with self.assertRaisesRegex(ValueError, "resonance|singular"):
                solve(**self.case, **options)

    def test_finite(self):
        for ratio, damping in ((.9, 0.), (1.1, 0.), (1., .2)):
            args = dict(self.case, drive_Hz=[ratio*self.hz], mass_per_s=damping)
            out = sparse_sweep(**args, observe=[3])["direct"]
            tip = complex(out["relative_real_m"][0][0][2], out["relative_imag_m"][0][0][2])
            w = 2*np.pi*ratio*self.hz
            expected = -51j/(240000 - 20.4*w*w + 1j*20.4*w*damping)
            np.testing.assert_allclose(tip, expected, rtol=1e-12)

    def test_coupled_direction(self):
        # M has eigenvalues 1 and 3. Along (1,-1) the dual norm
        # bound is sharp. Keep it independent of a common drive phase.
        mass = csr_matrix([[2., 1.], [1., 2.]])
        operator = csr_matrix([[1., 1.], [1., 1.]])
        for factor in (1., 1e-310j, 1e90+1e90j):
            x = np.array([factor, -factor])
            with self.assertRaisesRegex(ValueError, "undamped resonance"):
                _check_undamped_response(operator, mass, x, 2., 1/np.pi)
            _check_undamped_response(operator, mass, abs(x), 2., 1/np.pi)
        x = np.array([1., -1.])
        with self.assertRaisesRegex(ValueError, "undamped resonance"):
            _check_undamped_response(operator+2e-12*mass, mass, x, 2., 1/np.pi)
        _check_undamped_response(operator+8e-12*mass, mass, x, 2., 1/np.pi)
