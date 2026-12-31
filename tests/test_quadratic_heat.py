import unittest
import numpy as np

from os_physics import examples, solve, quadratic_heat


class QuadraticHeat(unittest.TestCase):
    def setUp(self):
        x = np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,1],[1,0,1],[0,1,1]])
        cells = np.array([[0,1,2,5],[0,4,1,5],[0,3,4,5]])
        self.model = dict(nodes_m=np.vstack((x, x+[0,0,1])),
                          tetrahedra=np.vstack((cells, cells+6)),
                          material_ids=[0]*3+[1]*3, conductivity_W_mK=[1.,2.],
                          reference_K=300, generation_W_m3=[2.]*3+[0.]*3,
                          contacts=[dict(faces=[[3,4,5]], other=[[6,7,8]], h_W_m2K=2)])

    def test_generated_contact(self):
        r = quadratic_heat.solve(**self.model,
            baths=[dict(faces=[[9,10,11]], h_W_m2K=1, bath_K=300)])
        self.assertAlmostEqual(r["history"][0]["contact_W"][0], 1.)
        self.assertAlmostEqual(r["history"][0]["bath_W"][0], 1.)
        x = self.model["nodes_m"]
        edges = np.asarray(r["mid_edges"])
        z = x[edges, 2].mean(axis=1)
        np.testing.assert_allclose(r["mid_temperature_K"],
            np.where(edges[:, 0] < 6, 305-z*z, 304-z), atol=1e-11, rtol=0)
        self.assertAlmostEqual(np.mean(r["moments"]["cell_mean_K"][:3]), 5-1/3)
        self.model["contacts"][0]["other"] = [[7,6,8]]
        with self.assertRaisesRegex(ValueError, "coincident"):
            quadratic_heat.solve(**self.model)

    def test_storage(self):
        r = quadratic_heat.solve(**self.model, initial_K=300, times_s=[0,1,3],
                                 capacity_J_m3K=[1,2])
        for row in r["history"]:
            self.assertAlmostEqual(row["storage_W"], 1.)
            self.assertGreater(row["contact_W"][0], 0.)

    def test_lens(self):
        case = examples.load("lens_gradient")
        case["order"] = case["thermal"]["order"] = 2
        case["refraction"]["quadratic"] = True
        result = solve(case)
        self.assertEqual(solve(result["case"]), dict(result["fields"], kind="solid", metadata={}))
        self.assertAlmostEqual(result["thermal"]["history"][0]["bath_W"][0], .23)
        path = result["refraction"]["displaced"][0]["path"]
        self.assertEqual(path["temperature"], "quadratic_heat")
