"""Independent transfer functions for a translating base tracing an ellipse."""
import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.base_response import sparse_sweep, sweep


class Phasor(unittest.TestCase):
    def setUp(self):
        path = Path(__file__).resolve().parents[1]/"studies/base_sweep.json"
        self.case = json.loads(path.read_text())
        self.case.update(drive_Hz=[5., 10.], base_m_s2=[1., 0., .1],
                         base_imag_m_s2=[0., -1., .2])
        self.model = dict(self.case["structure"], kind="solid_modes", modes=3,
                          damping_ratio=.02, **{k: self.case[k] for k in
                                              ("drive_Hz", "base_m_s2", "base_imag_m_s2")})

    def check(self, fields, modal=False):
        w = 2*np.pi*np.array([5., 10.])[:, None]
        square = np.array([4000., 4000., 12000.])
        damping = .04*np.sqrt(square) if modal else 2+.0002*square
        base = np.array([1., -1j, .1+.2j])
        expected = -2.5*base/(square-w*w+1j*w*damping)
        u = np.array(fields["relative_real_m"])+1j*np.array(fields["relative_imag_m"])
        a = (np.array(fields["absolute_accel_real_m_s2"])
             + 1j*np.array(fields["absolute_accel_imag_m_s2"]))
        np.testing.assert_allclose(u[:, -1], expected, rtol=1e-12)
        np.testing.assert_allclose(a[:, -1], base-w*w*expected, rtol=1e-12)
        np.testing.assert_array_equal(a[:, 0], [base, base])

    def test_direct_and_modal(self):
        dense = sweep(**self.case)
        self.check(dense["direct"])
        self.check(dense["truncations"][-1])
        self.check(solve(self.model), modal=True)
        del self.case["counts"]
        sparse = sparse_sweep(**self.case, observe=[0, 3])
        self.check(sparse["direct"])
        for record in (sparse, dense):
            json.dumps(record, allow_nan=False)
            self.assertEqual(record["base_imag_m_s2"], [0., -1., .2])
            self.assertEqual(record["base_m_s2"], [1., 0., .1])

    def test_real_sweep(self):
        self.case["drive_Hz"] = [0., 5.]
        del self.case["base_imag_m_s2"]
        zero = sweep(**self.case, base_imag_m_s2=[0., 0., 0.])
        self.assertEqual(zero.pop("base_imag_m_s2"), [0.]*3)
        self.assertEqual(zero, sweep(**self.case))

    def test_invalid_quadrature(self):
        for update in (dict(base_imag_m_s2=[0.]), dict(base_imag_m_s2=[0., np.nan, 1.]),
                       dict(drive_Hz=[0., 1.])):
            with self.assertRaises(ValueError):
                sweep(**dict(self.case, **update))
        with self.assertRaises(ValueError):
            solve(dict(self.model, drive_Hz=None, base_m_s2=None, damping_ratio=0))
