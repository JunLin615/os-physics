from fractions import Fraction as Q
import unittest

import numpy as np

from os_physics.modal_pencil import certify


class ModalCoupling(unittest.TestCase):
    def test_within_band_errors(self):
        # Normalization and energy defects, all internal to the blocks.
        mass = np.diag([1, 1, Q(1001, 1000), 1])
        k = np.diag([1, 2, 4, 5]).astype(object)
        k[0, 1] = k[1, 0] = Q(1, 10)
        k[2, 3] = k[3, 2] = Q(1, 5)
        box = certify(mass, k, [1, 2, 4, 5], np.eye(4), 2)
        self.assertEqual(box["projector_error"], 0)
        self.assertGreater(box["square_error_s2"], 0)
        # A different cut exposes the coupling.
        self.assertGreater(certify(mass, k, [1, 2, 4, 5], np.eye(4), 1)["projector_error"], 0)

    def test_weak_leakage(self):
        # One low mode rotates by arcsin(100/2501). The other low mode
        # contains the largest eigenvalue error.
        s, c = Q(100, 2501), Q(2499, 2501)
        k = [[Q(3, 2), 0, 0], [0, 2+2*s*s, 2*s*c], [0, 2*s*c, 4-2*s*s]]
        d = [1, 2, 4]
        report = certify(np.eye(3), k, d, np.eye(3), 2)
        self.assertGreaterEqual(report["projector_error"], s)
        self.assertLess(report["projector_error"], Q(2, 25))

    def test_mass_and_stiffness_coupling(self):
        # Symmetric candidate whitening, direct dense projector in
        # those coordinates. Rotate both blocks with repeated modes.
        rng = np.random.default_rng(175)
        d = np.array([1, 1, 4, 4, 6, 6])
        for _ in range(8):
            a, b = rng.normal(size=(2, 6, 6))*1e-4
            mass = np.eye(6)+a+a.T
            k = np.diag(d)+b+b.T
            w, v = np.linalg.eigh(mass)
            whitening = (v/np.sqrt(w))@v.T
            _, basis = np.linalg.eigh(whitening@k@whitening)
            for cut in (2, 4):
                report = certify(mass, k, d, np.eye(6), cut)
                self.assertGreater(report["projector_error"], np.linalg.norm(basis[:cut, cut:], 2))
        with self.assertRaises(ArithmeticError):
            certify(mass, k, d, np.eye(6), 3)
