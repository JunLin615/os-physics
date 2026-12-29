import unittest

import numpy as np

from benchmarks.shoe_face_mesh import prolong, hot_area
from benchmarks.shoe_folds import dense_coupon, geometry


class FaceMesh(unittest.TestCase):
    def test_nested_p1(self):
        corners = np.array([301., 310., 303., 319., 304., 309., 302., 321.])
        np.testing.assert_array_equal(prolong(corners, 1), corners)
        values = prolong(corners, 2)
        # The center lies on the body diagonal, not a trilinear average.
        self.assertEqual(values[13], 311.)
        self.assertEqual(values[14], (310.+321.)/2)
        self.assertEqual(max(values), 321.)
        for n in (2, 3):
            mesh = geometry(n)
            nodes = np.array(mesh["nodes_m"])
            fine = prolong(corners, n)
            # Integrate the temperature on every refined tetrahedron.
            centroid = fine[np.array(mesh["tetrahedra"])].mean()
            coarse = corners[np.array(geometry(1)["tetrahedra"])].mean()
            self.assertAlmostEqual(centroid, coarse)
            np.testing.assert_allclose(prolong(300+np.array(geometry(1)["nodes_m"]) @ [10, 20, 30], n),
                                       300+nodes @ [10, 20, 30], atol=1e-12, rtol=0)

    def test_uniform_compression(self):
        # Axial compliance of coupon and stop in series.
        mechanics, P, volumes, H = dense_coupon(nodal=True, divisions=2)
        stress, B, area = mechanics(np.full(27, 12.))
        pressure = (.02*2e-5*12-2e-6)/(.02/70e9+1/5e12)
        np.testing.assert_allclose(stress, -pressure, rtol=1e-11)
        self.assertAlmostEqual(area, 1e-4, places=13)
        self.assertAlmostEqual(B.sum(), .01*pressure*1e-4, places=10)
        self.assertAlmostEqual(volumes.sum(), 2e-6, places=14)
        np.testing.assert_allclose(H.sum(axis=1), 0., atol=1e-14)
        np.testing.assert_allclose(P.sum(axis=1), 1.)

    def test_input(self):
        for n in (0, 1.5, True):
            with self.assertRaises(ValueError):
                prolong([300.]*8, n)
        for bad in ([300.]*7, [np.inf]*8, [0.]*8):
            with self.assertRaises(ValueError):
                prolong(bad, 2)

    def test_refined_face_against_production(self):
        from benchmarks.shoe_branches import model
        from os_physics import solid, contact_heat

        mesh = model(1, 0., divisions=2)["structure"]
        rise = prolong([301.5, 319.7, 301.3, 310., 301.5, 313.1, 301.5, 307.7], 2)-300
        np.testing.assert_allclose(mesh["nodes_m"], geometry(2)["nodes_m"])
        fields = solid.solve(**mesh, delta_K=rise)
        face = contact_heat.front(mesh["nodes_m"], mesh["stops"][0],
                                  fields["displacement_m"], 300+rise, 320., .01)
        stress, B, area = dense_coupon(nodal=True, divisions=2)[0](rise)
        self.assertTrue(0 < area < 1e-4)
        np.testing.assert_allclose(stress, np.array(fields["stress_Pa"])[:, 0], atol=.01)
        self.assertAlmostEqual(area, face["active_area_m2"], places=11)
        self.assertAlmostEqual((B @ (rise-20)).sum(), face["heat_W"], places=7)

    def test_bath_crossing(self):
        # Linear ramp in y from 317 to 321 K leaves one quarter above bath.
        temperatures = 317+400*np.array(geometry(1)["nodes_m"])[:, 1]
        for n in (1, 2, 3):
            self.assertAlmostEqual(hot_area(prolong(temperatures, n)-300, n), 25e-6, places=14)
