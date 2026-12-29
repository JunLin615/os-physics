import unittest
import numpy as np
from os_physics import solve
from os_physics.solid import _foundation


def block(order):
    mesh = solve(dict(kind="mesh", frame="bench", shape=[1, 1, 1], size_m=[.01]*3))
    return dict(kind="solid", frame="bench", nodes_m=mesh["nodes_m"],
                tetrahedra=mesh["tetrahedra"], material_ids=[0]*6,
                materials=[dict(E_Pa=1e9, nu=0.)], fixed=[], order=order,
                foundations=[dict(faces=mesh["faces"]["z-"], stiffness_N_m3=1e11)],
                tractions=[[face,[0,0,-1e5]] for face in mesh["faces"]["z+"]])


class Foundation(unittest.TestCase):
    def test_bar_and_support_in_series(self):
        for order in (1, 2):
            case = block(order)
            result = solve(case)
            expected = np.zeros((8,3))
            expected[:,2] = -1e-6 - 1e-4*np.array(case["nodes_m"])[:,2]
            np.testing.assert_allclose(result["displacement_m"], expected, atol=1e-17)
            np.testing.assert_allclose(result["foundation_force_N"], [0,0,10], atol=1e-10)
            self.assertAlmostEqual(result["foundation_energy_J"], 5e-6, places=14)

    def test_quartic_moment(self):
        from itertools import combinations
        x = np.vstack((np.zeros(3), np.eye(3)))
        edges = list(combinations(range(4),2))
        patch = dict(faces=[[2,0,1]], stiffness_N_m3=1.)
        K = _foundation(x, [[0,1,2,3]], edges, [patch], 30)
        xyz = np.vstack((x, x[np.array(edges)].mean(axis=1)))
        u = np.zeros_like(xyz)
        u[:,2] = xyz[:,0]**2
        self.assertAlmostEqual(u.ravel() @ (K @ u.ravel()), 1/30)

    def test_invalid(self):
        for faces,k in (([],1.), ([[1,2,20]],1.), ([[1,2,3]],0.)):
            with self.assertRaises(ValueError):
                solve(dict(block(1), foundations=[dict(faces=faces, stiffness_N_m3=k)]))
        case = block(2)
        case["foundations"] *= 2
        with self.assertRaises(ValueError):
            solve(case)

    def test_two_opposed_foundations(self):
        # Uniaxial bar pushed down by a prescribed top traction. Splitting
        # the force between two springs probes independently assigned k.
        for order in (1, 2):
            case = block(order)
            case["foundations"].append(dict(faces=[face for face,_ in case["tractions"]],
                                             stiffness_N_m3=2e11))
            out = solve(case)
            # Bottom spring and bar in series have 0.5e11 N/m³, in
            # parallel with the upper 2e11. Top and bottom move 400/200 nm.
            z = np.asarray(case["nodes_m"])[:,2]
            np.testing.assert_allclose(np.asarray(out["displacement_m"])[:,2],
                                       -2e-7*(1+z/.01), atol=1e-17)
            np.testing.assert_allclose(out["foundation_force_N"], [0,0,10], atol=1e-10)
            self.assertAlmostEqual(out["foundation_energy_J"], 1.8e-6, places=14)
            np.testing.assert_allclose([p["force_N"][2] for p in out["foundation_resultants"]], [2.,8.])
            np.testing.assert_allclose(out["foundation_resultants"][0]["moment_Nm"],
                                       [.01,-.01,0.], atol=1e-12)

    def test_oblique_spring(self):
        x = np.vstack((np.zeros(3), np.eye(3)))
        normal = np.ones(3)/np.sqrt(3)
        tangent = np.array([1.,-1.,0.])
        area = np.sqrt(3)/2
        for face in ([1,2,3],[3,2,1]):
            patch = dict(faces=[face], normal_N_m3=5., tangent_N_m3=2.)
            K = _foundation(x, [[0,1,2,3]], None, [patch], 12)
            u = np.tile(normal+tangent, 4)
            total = (K @ u).reshape(-1,3).sum(axis=0)
            np.testing.assert_allclose(total, area*(5*normal+2*tangent))
        case = block(1)
        patch = case["foundations"][0]
        del patch["stiffness_N_m3"]
        patch.update(normal_N_m3=1e11, tangent_N_m3=0.)
        with self.assertRaisesRegex(ValueError, "rigid modes"):
            solve(case)
