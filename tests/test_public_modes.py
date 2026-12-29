import unittest
import numpy as np

from benchmarks.public_modes import compare, end_projection


class PublicModes(unittest.TestCase):
    def test_orthonormal_sensor_geometry(self):
        face = np.array([[20, y, z] for y in (0, .5) for z in (0, 1)])
        shifts = np.tile(np.eye(3)[:, None, :], (1, 4, 1))/2
        spin = np.cross([1, 0, 0], face-face.mean(axis=0))
        modes = np.vstack((shifts, (spin/np.linalg.norm(spin))[None]))
        np.testing.assert_allclose(end_projection(face, modes), np.eye(4), atol=1e-15)

    def test_bending_and_twist(self):
        result = compare(1)
        self.assertEqual([m["dominant"] for m in result["modes"][:6]], ["y", "z", "y", "z", "y", "twist"])
        self.assertIsNone(result["modes"][5]["bending_Hz"])
        self.assertAlmostEqual(result["modes"][0]["bending_Hz"], 2.01925, 5)
        self.assertEqual([s["nullity"] for s in result["cluster"].values()], [2, 1, 0])
