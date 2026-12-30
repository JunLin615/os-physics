"""A partial repeated eigenspace cannot define harmonic transfer."""
import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.solid_modes import _harmonic


class Cluster(unittest.TestCase):
    def setUp(self):
        path = Path(__file__).resolve().parents[1]/"examples/solid_modes.json"
        self.case = json.loads(path.read_text())
        self.case.update(base_m_s2=[1, 1, 0])

    def test_shear_pair(self):
        for patches in ([], [dict(faces=[[1, 2, 3]], stiffness_N_m3=1.e5)]):
            case = dict(self.case, foundations=patches)
            with self.assertRaisesRegex(ValueError, "splits a repeated mode"):
                solve(dict(case, modes=1))
            pair = solve(dict(case, modes=2))
            full = solve(case)
            self.assertEqual(len(pair["frequency_Hz"]), 2)
            np.testing.assert_allclose(pair["relative_real_m"], full["relative_real_m"],
                                       atol=1e-15, rtol=1e-12)
        shape = solve(dict(self.case, modes=1, drive_Hz=None, base_m_s2=None, damping_ratio=0))
        self.assertEqual(len(shape["mode_shapes"]), 1)

    def test_isolated_shear(self):
        # The y spring leaves the x oscillator at 4000 rad²/s².
        patch = dict(faces=[[1, 2, 3]], direction=[0, 1, 0], stiffness_N_m3=1.e5)
        one = solve(dict(self.case, modes=1, foundations=[patch]))
        self.assertEqual(len(one["frequency_Hz"]), 1)
        np.testing.assert_allclose(one["relative_real_m"][0][3], [-.000625, 0, 0],
                                   atol=1e-15, rtol=0)

    def test_repeated_quadratic(self):
        # Two disconnected identical clamped tetrahedra double every frequency.
        copy = [[x+2, y, z] for x, y, z in self.case["nodes_m"]]
        case = dict(self.case, order=2, nodes_m=self.case["nodes_m"]+copy,
                    tetrahedra=[[0, 1, 2, 3], [4, 5, 6, 7]], material_ids=[0, 0],
                    fixed=self.case["fixed"]+list(range(12, 21)))
        with self.assertRaisesRegex(ValueError, "splits a repeated mode"):
            solve(dict(case, modes=1))
        pair = solve(dict(case, modes=2))
        self.assertEqual(len(pair["mode_shapes"]), 2)
        self.assertAlmostEqual(*pair["frequency_Hz"])

    def test_basis_rotation(self):
        # Two independent shear coordinates on one tip, mass 20 kg each.
        def response(rotation):
            phi = np.eye(3)[:, :2] @ rotation/np.sqrt(20.)
            fields = _harmonic(np.array([4000., 4000.]), phi, 50*phi.T,
                               [10.], [1., 0., 0.], .02, [0., -1., 0.])
            return np.array(fields["relative_real_m"])+1j*np.array(fields["relative_imag_m"])
        np.testing.assert_allclose(response(np.eye(2)), response([[.6, -.8], [.8, .6]]),
                                   rtol=1e-14, atol=1e-16)
