import unittest

import numpy as np

from benchmarks.platen_feedback import _plate
from benchmarks.shoe_strip_compliance import Platen, compare
from os_physics import mesh, solid


class ExpansionTests(unittest.TestCase):
    def plate(self):
        yz = np.array([[0., 0.], [.01, 0.], [0., .01], [.01, .01]])
        faces = np.array([[0, 1, 3], [0, 3, 2]])
        return Platen(yz, faces, [1, 1], 7e9, layers=2, alpha_per_K=1e-5, sheet_n=3)

    def test_affine_sheet_matches_volume_load_and_energy(self):
        plate = self.plate()
        y = _plate(3)[0]
        rise = lambda yz: 2.+yz @ [250., -500.]
        plate.thermal = plate.sheet.loads(rise(y), plate.u)
        f = np.zeros((4, 3))
        plate.correct(plate.residual(f), 1.)
        g = mesh.solve([2, 1, 1], [.001, .01, .01], "bench")
        fields = solid.solve(g["nodes_m"], g["tetrahedra"],
                             [dict(E_Pa=7e9, nu=.25, alpha_per_K=1e-5)],
                             [0]*12, [3*i+j for i in plate.rear for j in range(3)],
                             "bench", delta_K=rise(plate.x[:, 1:]), energy_audit=True)
        np.testing.assert_allclose(plate.u, fields["displacement_m"], atol=1e-20)
        self.assertAlmostEqual(plate.report(f)["energy_J"], fields["elastic_energy"]["solid_J"],
                               delta=1e-20)

    def test_interior_hat(self):
        plate = self.plate()
        T = np.zeros(16)
        T[5] = 1.
        plate.thermal = plate.sheet.loads(T, plate.u)
        # Six incident triangles, mean squared barycentric coordinate 1/6.
        expected = .5*1e-7*3*7e9/(1-2*.25)*1e-10/18
        self.assertAlmostEqual(plate.sheet.energy(plate.u), expected, delta=1e-22)
        self.assertGreater(np.linalg.norm(plate.thermal), 0.)
        with self.assertRaises(ValueError):
            plate.sheet.loads(T[:-1], plate.u)

    def test_rocking(self):
        result = compare(alpha_per_K=1e-6)
        self.assertTrue(result["converged"])
        self.assertGreater(result["trace"][0]["platen_update_K"], .001)
        end = result["trace"][-1]
        self.assertLessEqual(end["platen_update_K"], 1e-12)
        self.assertLess(end["force_N"][0], -2.6)
        self.assertTrue(end["pair_exceeded"])
