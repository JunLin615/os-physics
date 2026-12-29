import json
from pathlib import Path
from unittest import TestCase

import numpy as np

from os_physics import solve, mesh, surface_contact


class SurfaceContact(TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/surface_contact.json").read_text())
        self.patch = self.case["patches"][0]
        self.structure = self.case["structure"]

    def test_uniform_slide_release(self):
        result = solve(self.case)
        a, b, c = result["history"]
        self.assertAlmostEqual(sum(result["weight_m2"]), .0001)
        np.testing.assert_allclose(a["pressure_Pa"], 1.e5)
        np.testing.assert_allclose(a["temperature_K"], [320, 310]*4)
        self.assertAlmostEqual(sum(a["heat_out_W"]), 1.)
        self.assertEqual(b["state"], ["slip"]*6)
        self.assertGreater(np.ptp(b["pressure_Pa"]), 10000)
        np.testing.assert_allclose(np.linalg.norm(b["shear_Pa"], axis=1),
                                   .3*np.array(b["pressure_Pa"]))
        for row in (a, b, c):
            self.assertLess(abs(row["balance_W"]), 1e-10)
            reaction = np.sum(row["structure"]["reaction_N"], axis=0)
            np.testing.assert_allclose(reaction, -np.sum(row["force_N"], axis=0), atol=1e-8)
        self.assertEqual(c["state"], ["open"]*6)
        np.testing.assert_allclose(c["force_N"], 0.)
        np.testing.assert_allclose(c["temperature_K"], 320.)
        self.assertEqual(sum(c["heat_out_W"]), 0.)

    def test_two_normals_and_shear_history(self):
        self.structure["fixed"] = list(range(24))
        y = mesh.solve([1]*3, [.01]*3, "bench")["faces"]["y-"]
        self.case["patches"].append(dict(self.patch, faces=y, bath_K=330))
        self.case["steps"] = [dict(support_m=[[-1.e-6, j*3.e-6, j*4.e-6], [0, 2.e-6, 0]])
                              for j in (1, .8)]
        result = solve(self.case)
        a, b = result["history"]
        np.testing.assert_allclose(np.sum(a["force_N"], axis=0), [-10., 21.8, 2.4])
        self.assertEqual(b["state"], ["stick"]*12)
        np.testing.assert_allclose(np.sum(b["force_N"], axis=0), [-10., 21.2, 1.6])
        self.assertGreater(min(b["heat_out_W"][:6]), 0)
        self.assertLess(max(b["heat_out_W"][6:]), 0)
        self.assertLess(abs(b["balance_W"]), 1e-10)

    def test_two_deformable_cubes(self):
        m = mesh.solve([1]*3, [.01]*3, "bench", origin_m=[.01, 0, 0])
        self.structure["nodes_m"] += m["nodes_m"]
        self.structure["tetrahedra"] += (np.array(m["tetrahedra"])+8).tolist()
        self.structure["material_ids"] *= 2
        self.structure["fixed"] += [3*(i+8)+j for i in m["node_sets"]["x+"] for j in range(3)]
        self.patch.pop("bath_K")
        self.patch.update(other=(np.array(self.patch["faces"])+7).tolist(), preload_Pa=3.e5)
        self.case["steps"] = [{}]
        self.case["thermal"]["fixed_K"].update({str(i+8):290 for i in m["node_sets"]["x+"]})
        self.case["thermal"]["nodal_power_W"] *= 2
        r = solve(self.case)["history"][0]
        np.testing.assert_allclose(r["pressure_Pa"], 1.e5)
        np.testing.assert_allclose(r["temperature_K"], [320,310]*4+[300,290]*4)
        self.assertAlmostEqual(sum(r["heat_out_W"]), 1.)
        self.assertAlmostEqual(sum(r["sink_W"]), 0.)
        reaction = np.array(r["structure"]["reaction_N"])
        np.testing.assert_allclose(reaction[:8].sum(axis=0), [10,0,0], atol=1e-9)
        np.testing.assert_allclose(reaction[8:].sum(axis=0), [-10,0,0], atol=1e-9)

    def test_feedback(self):
        # Uniform heating and frictionless compression.
        self.structure["materials"][0]["alpha_per_K"] = 1.e-4
        self.structure["fixed"] = [3*i for i in (0,2,4,6)] + [1,2,8]
        self.patch["mu"] = 0.
        self.case["steps"] = [{}]
        self.case["thermal"].update(fixed_K={}, nodal_power_W=[0.]*8)
        # Seed a 10 N spring bias for a thermal path at the reference temperature.
        self.patch["preload_Pa"] = 1.e5
        for face in self.patch["faces"]:
            for i in face:
                self.case["thermal"]["nodal_power_W"][i] += .3/6
        # Bias after relaxation = 5 N, thermal increment = 5 N/K. d(d+1) = 6.
        r = solve(self.case)["history"][0]
        np.testing.assert_allclose(r["temperature_K"], 302., atol=1e-6)
        np.testing.assert_allclose(r["pressure_Pa"], 1.5e5, rtol=1e-6)
        np.testing.assert_allclose(np.array(r["structure"]["stress_Pa"])[:, 0], -1.5e5, rtol=1e-6)
        with self.assertRaisesRegex(RuntimeError, "thermal contact"):
            solve(dict(self.case, max_coupling=1))

    def test_oblique_tangent(self):
        n = np.array([[1.,2.,3.]])/np.sqrt(14.)
        x = np.array([[-3., -2., 1.]])
        params = np.array([[3.], [2.], [.4], [0.], [0.]])
        def evaluate(x):
            p, s, J, *_ = surface_contact._law(x, 0.*x, n, params)
            return (n*p[:, None]+s)[0], J[0]
        h = 1e-5
        finite = [(evaluate(x-h*e)[0]-evaluate(x+h*e)[0])/(2*h) for e in np.eye(3)]
        np.testing.assert_allclose(evaluate(x)[1], np.array(finite).T, atol=1e-9)

    def test_failures(self):
        with self.assertRaisesRegex(RuntimeError, "equilibrium"):
            solve(dict(self.case, max_iterations=1))
        with self.assertRaisesRegex(ValueError, "constrain"):
            solve(dict(self.case, structure=dict(self.structure, fixed=[])))
        self.patch["faces"] *= 2
        with self.assertRaisesRegex(ValueError, "exterior"):
            solve(self.case)

    def test_heat_sequence(self):
        step = self.case["steps"][0]
        self.case["steps"] = [step, dict(step, extra_power_W=[0, .25]*4), step]
        for row, Q, T in zip(solve(self.case)["history"], [0,1,0], [310,315,310]):
            self.assertEqual(row["input_W"], Q)
            self.assertAlmostEqual(sum(row["heat_out_W"]), (T-300)/10)
            self.assertAlmostEqual(row["balance_W"], 0.)
        del self.case["thermal"]
        self.patch.pop("bath_K")
        self.patch.pop("slope_W_KN")
        with self.assertRaisesRegex(ValueError, "requires thermal"):
            solve(self.case)
