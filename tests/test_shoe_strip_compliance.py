import unittest

import numpy as np

from benchmarks.shoe_strip_balance import stroke
from benchmarks.shoe_strip_compliance import Platen


class PlatenTests(unittest.TestCase):
    def test_uniform_series_spring(self):
        yz = np.array([[0., 0.], [.01, 0.], [0., .01], [.01, .01]])
        faces = np.array([[0, 1, 3], [0, 3, 2]])
        # Normal contact spring in series with a zero-Poisson layer.
        k, E, approach = 1e12, 7e9, 1e-6
        exact = approach/(1/k+.001/E)
        for layers in (1, 2):
            plate = Platen(yz, faces, [1, 1], E, nu=0., layers=layers)
            # Consistent linear triangle mass integrates pressure times shape.
            M = np.zeros((4, 4))
            for face in faces:
                M[np.ix_(face, face)] += 5e-5*(np.eye(3)+1.)/12
            f = np.zeros((4, 3))
            for _ in range(20):
                f[:, 0] = -M @ (k*(approach-plate.u[plate.nodes, 0]))
                plate.correct(plate.residual(f), 1.)
            np.testing.assert_allclose(f[:, 0].sum(), -exact*1e-4, rtol=1e-12)
            np.testing.assert_allclose(plate.u[plate.nodes, 0], exact*.001/E, rtol=1e-12)
            self.assertAlmostEqual(plate.report(f)["energy_J"], .5*1e-7*exact**2/E, delta=1e-18)

    def test_equilibrium_and_stiff_limit(self):
        def solve(E):
            option = None if E is None else dict(E_Pa=E)
            return stroke([0., .12e-6], entry=True, ramp=True, platen=option)

        (_, rigid), (first, soft), (_, stiff) = map(solve, (None, 7e9, 1e20))
        np.testing.assert_allclose(stiff["force_N"], rigid["force_N"], atol=1e-10, rtol=0.)
        self.assertGreater(soft["force_N"][0], rigid["force_N"][0])
        self.assertTrue(first["pair_exceeded"])
        self.assertFalse(soft["pair_exceeded"])
        plate = soft["platen"]
        self.assertLess(plate["residual_N"], 1e-10)
        np.testing.assert_allclose(plate["defect_N"], 0., atol=5e-10)
        np.testing.assert_allclose(plate["defect_Nm"], 0., atol=5e-12)
        self.assertGreater(plate["energy_J"], 0.)
        with self.assertRaises(ValueError):
            solve(-1.)
