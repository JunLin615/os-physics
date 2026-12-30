from fractions import Fraction as Q
import unittest

from benchmarks.base_probe_wave_assembly import ideal, study
from benchmarks.base_probe_wave_drag import SIZE
from os_physics.mesh import solve as mesh


class AssemblyError(unittest.TestCase):
    def test_exact_rigid_rotation_shear_and_mass(self):
        for mirror in ("", "xyz"):
            grid = mesh([2, 2, 2], list(SIZE), "bench", mirror_axes=mirror)
            K, M, volume = ideal(grid)
            x = [Q(i % 3*6, 100) for i in range(27)]
            y = [Q((i//3) % 3*12, 100) for i in range(27)]
            rotation = [v for j in range(27) for v in (-y[j], x[j], 0)]
            shear = [v for j in range(27) for v in (y[j], 0, 0)]
            residual = [Q(0)]*81
            for (i, j), a in K.items():
                self.assertEqual(a, K[j, i])
                residual[i] += a*rotation[j]
            self.assertFalse(any(residual))
            energy = sum(shear[i]*a*shear[j] for (i, j), a in K.items())
            self.assertEqual(energy, 768000*48*volume)
            self.assertEqual(sum(M.values()), 3*1200*48*volume)

    def test_assembly_only(self):
        result = study(26)
        self.assertGreater(result["stiffness_error_N_m"], 0)
        self.assertGreater(result["registration_nm"], 0)
        self.assertLess(result["reading_nm"], .0017)
