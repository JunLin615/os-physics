import unittest

import numpy as np
from scipy.linalg import eigh

from benchmarks.base_matrix import tensor
from benchmarks.base_probe_sparse_patch import assemble, case, acceleration_drive, study
from benchmarks.base_probe_tensor import study as dense


class SparsePatch(unittest.TestCase):
    def test_matrices_and_energy(self):
        M, K, load, read = assemble(1)
        mass, stiffness, rigid, *_ = tensor(1)
        np.testing.assert_allclose(M.toarray(), mass, atol=1e-15)
        np.testing.assert_allclose(K.toarray(), stiffness, atol=1e-9)
        np.testing.assert_allclose(load, rigid, atol=1e-15)
        w2, modes = eigh(stiffness.astype(float), mass.astype(float))
        w2, modes = w2[9:], modes[:, 9:]
        data = case([2, 1, 1], "")
        drive = acceleration_drive(data["times_s"], data["acceleration_logs"], 3)
        force = -np.array(drive["support_m_s2"]) @ load.T @ modes
        ramps = np.diff(force, axis=0)/np.diff(drive["times_s"])[:, None]
        jumps = np.diff(ramps, axis=0, prepend=0.)
        amplitudes = jumps*np.sqrt(1/w2+(20/w2+.0001)**2)
        expected = np.linalg.norm(read @ modes/w2)*np.linalg.norm(amplitudes, axis=1).sum()
        self.assertAlmostEqual(study(1)["remainder_m"], expected, delta=1e-15)

    def test_full_response(self):
        for n in (1, 2):
            full = dense(n, patch_m=(.02, .02))["patch"]["predicted_m"]
            row = study(n)
            error = np.subtract(row["corrected_m"][0], full)
            self.assertLess(abs(error).max(), row["remainder_m"])
        with self.assertRaisesRegex(ValueError, "splits"):
            study(1, count=1)
        with self.assertRaises(ValueError):
            study(2, offsets=(-.003,))
