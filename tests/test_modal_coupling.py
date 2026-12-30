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

    def test_remote_error_and_shared_shutter(self):
        from os_physics.modal_reduction import scan

        s, c = Q(100, 2501), Q(2499, 2501)
        k = [[Q(11, 4), 0, 0], [0, 3+s*s, s*c], [0, s*c, 4-s*s]]
        args = (np.eye(3), k, [2, 3, 4], np.eye(3))
        box = certify(*args, 2)
        self.assertEqual(box["square_error_s2"], Q(3, 4))
        self.assertEqual(box["cut_gap_lower_s2"], 1-2*s*s)
        self.assertLessEqual(s, box["projector_error"])
        self.assertLess(box["projector_error"], Q(1, 20))
        # True omitted signal under a 1 N step: sc (1-cos(2t))/4 m.
        f = [[0, 1, 0]]*2
        out = scan(*args, [2], [0, 2], f, [0, 0, 1], f, [0, 0, 1],
                   [0]*3, [[0, 1]], offset_s=(0, Q(1, 2)),
                   mass_per_s=0, stiffness_s=0)
        lo, hi = out[2]["intervals_m"][0][0]
        for t in np.linspace(0, .5, 11):
            mean = float(s*c)*(1-(np.sin(2*t+2)-np.sin(2*t))/2)/4
            self.assertLess(lo, mean)
            self.assertGreater(hi, mean)

    def test_block_minmax_independent_whitening(self):
        rng = np.random.default_rng(591)
        d = [2, 3, 4, 5, 6]
        for _ in range(8):
            a, b = rng.normal(size=(2, 5, 5))*.002
            m = np.eye(5)+a+a.T
            k = np.diag([2.75, 3, 4, 5, 6])+b+b.T
            w, v = np.linalg.eigh(m)
            r = (v/np.sqrt(w))@v.T
            values, vectors = np.linalg.eigh(r@k@r)
            for cut in range(1, 5):
                box = certify(m, k, d, np.eye(5), cut)
                self.assertGreater(box["cut_gap_lower_s2"], 0)
                self.assertLess(box["cut_gap_lower_s2"], values[cut]-values[cut-1])
                angle = np.linalg.norm(vectors[:cut, cut:], 2)
                self.assertGreater(box["projector_error"], angle)

    def test_interleaving_and_nominal_tie(self):
        for k, d in [([2.6, 2.4], [2, 3]), ([2, 3], [2, 2])]:
            with self.assertRaises(ArithmeticError):
                certify(np.eye(2), np.diag(k), d, np.eye(2), 1)
