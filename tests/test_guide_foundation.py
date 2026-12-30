import unittest

import numpy as np

from os_physics import solve


def specimen(order):
    mesh = solve(dict(kind="mesh", frame="bench", shape=[1]*3, size_m=[.01]*3))
    xyz = np.array(mesh["nodes_m"])
    # Constrain x on x-, y on y- and only the spring in z.
    fixed = [3*i+j for i, point in enumerate(xyz) for j in (0, 1) if point[j] == 0.]
    travel = [[i, 3e-6] for i, point in enumerate(xyz) if point[2] == 0.]
    patch = dict(faces=mesh["faces"]["z-"], stiffness_N_m3=1e11, direction=[0, 0, 2], travel_m=travel)
    return dict(kind="solid", frame="bench", nodes_m=mesh["nodes_m"], tetrahedra=mesh["tetrahedra"],
                material_ids=[0]*6, materials=[dict(E_Pa=1e9, nu=0.)], fixed=fixed,
                order=order, foundations=[patch], energy_audit=True,
                tractions=[[face,[0,0,-1e5]] for face in mesh["faces"]["z+"]])


class FoundationGuide(unittest.TestCase):
    def test_preload(self):
        for order in (1,2):
            case = specimen(order)
            out = solve(case)
            z = np.asarray(case["nodes_m"])[:, 2]
            np.testing.assert_allclose(np.asarray(out["displacement_m"])[:, 2], 2.e-6-1.e-4*z)
            self.assertAlmostEqual(out["foundation_energy_J"], 5.e-6, places=15)
            np.testing.assert_allclose(out["foundation_force_N"], [0., 0., 10.])
            work = out["elastic_energy"]["virtual_work_J"]
            self.assertAlmostEqual(work["springs"], 2.e-5, places=14)
            self.assertAlmostEqual(work["imbalance"], 0., places=14)

    def test_tangential_skew(self):
        for order in (1, 2):
            case = specimen(order)
            xyz = np.array(case["nodes_m"])
            patch = case["foundations"][0]
            patch["direction"] = [3., 4., 0.]
            for row in patch["travel_m"]:
                row[1] = float(xyz[row[0], 0]*1e-4)
            case.update(tractions=[], fixed=list(range(24)))
            # Fix quadratic interior and boundary midpoints by endpoint interpolation.
            out = solve(case)
            np.testing.assert_allclose(out["foundation_force_N"], [3., 4., 0.], atol=1e-12)
            self.assertAlmostEqual(out["foundation_energy_J"], 5.e-6/3, places=15)
            self.assertAlmostEqual(out["foundation_resultants"][0]["moment_Nm"][2], .01*(4*2/3-3/2))

    def test_modes(self):
        from pathlib import Path
        import json
        case = json.loads((Path(__file__).parents[1]/"examples/solid_modes.json").read_text())
        patch = dict(faces=[[1, 2, 3]], direction=[1, 1, 1], stiffness_N_m3=5.e5)
        normal = dict(faces=patch["faces"], normal_N_m3=5.e5, tangent_N_m3=0.)
        for order in (1, 2):
            a, b = (solve(dict(case, order=order, foundations=[f])) for f in (patch, normal))
            np.testing.assert_allclose(a["frequency_Hz"], b["frequency_Hz"])
        with self.assertRaisesRegex(ValueError, "static equilibrium"):
            solve(dict(case, foundations=[dict(patch, travel_m=[])]))

    def test_input(self):
        for updates in (dict(direction=[False, 1, 0]), dict(direction=[0]*3), dict(travel_m=[]),
                        dict(travel_m=[[0, 0.]]*4), dict(travel_m=[0])):
            case = specimen(1)
            case["foundations"][0].update(updates)
            with self.assertRaises(ValueError):
                solve(case)
