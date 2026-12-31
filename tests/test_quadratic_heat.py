import unittest
import numpy as np

from os_physics import examples, solve, quadratic_heat


class QuadraticHeat(unittest.TestCase):
    def test_affine_capacity(self):
        law = dict(reference_K=[299,300], slope_J_m3K2=[.5,.25], range_K=[[298,320]]*2)
        case = dict(self.model, initial_K=300, capacity_J_m3K=[2,3], times_s=[0,.2,1],
                    capacity_law=law, conductivity_law=dict(reference_K=[300]*2,
                    slope_W_mK2=[.01,-.01], range_K=[[298,320]]*2))
        r = quadratic_heat.solve(**case)
        for row in r["history"]:
            self.assertAlmostEqual(row["storage_W"], 1.)
            self.assertGreater(row["contact_W"][0],0)
        # Independently reconstruct integrated enthalpy from cell moments.
        m = r["moments"]
        t = np.array(m["cell_mean_K"])
        squared = t*t+m["cell_variance_K2"]
        h = np.repeat([2.5,3],3)*t+np.repeat([.25,.125],3)*squared
        self.assertAlmostEqual(h[:3].sum()/6, 1-sum(
            row["contact_W"][0]*dt for row,dt in zip(r["history"], [.2,.8])))
        self.assertAlmostEqual(h.sum()/6,1)
        case.update(times_s=[0,1], generation_W_m3=[6]*3+[6.5]*3)
        r = quadratic_heat.solve(**case)
        np.testing.assert_allclose(r["temperature_K"]+r["mid_temperature_K"],302,atol=1e-10,rtol=0)
        law["range_K"][0][1] = 301
        with self.assertRaisesRegex(ValueError, "capacity range"):
            quadratic_heat.solve(**case)

    def setUp(self):
        x = np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,1],[1,0,1],[0,1,1]])
        cells = np.array([[0,1,2,5],[0,4,1,5],[0,3,4,5]])
        self.model = dict(nodes_m=np.vstack((x, x+[0,0,1])),
                          tetrahedra=np.vstack((cells, cells+6)),
                          material_ids=[0]*3+[1]*3, conductivity_W_mK=[1.,2.],
                          reference_K=300, generation_W_m3=[2.]*3+[0.]*3,
                          contacts=[dict(faces=[[3,4,5]], other=[[6,7,8]], h_W_m2K=2)])

    def test_tabulated_cycle(self):
        # Integrate two trapezoids over 300..301..303 K, then reverse.
        law = dict(tables=[dict(temperature_K=[299,301,304], capacity_J_m3K=[1,3,9]),
                           dict(temperature_K=[295,301,305], capacity_J_m3K=[4,4,2])])
        power = [12.5]*3+[11.]*3
        case = dict(self.model, initial_K=300, capacity_J_m3K=[2,4], times_s=[0,1],
                    capacity_law=law, generation_W_m3=power,
                    conductivity_law=dict(tables=[dict(temperature_K=[299,302,310],
                        conductivity_W_mK=[1,np.diag([1,2,3]),1.5])]*2))
        for target in (303,300):
            result = quadratic_heat.solve(**case)
            np.testing.assert_allclose(result["temperature_K"]+result["mid_temperature_K"],
                                       target, atol=1e-10, rtol=0)
            for row in result["history"]:
                self.assertAlmostEqual(row["imbalance_W"], 0, places=10)
            case.update(times_s=[0,1,2], loads=[{}, dict(generation_W_m3=-np.array(power))])
        law["tables"][1]["temperature_K"][2] = 302
        with self.assertRaisesRegex(ValueError, "outside table"):
            quadratic_heat.solve(**case)

    def test_tabulated_affine(self):
        case = dict(self.model, initial_K=300, capacity_J_m3K=[2,3], times_s=[0,.2,1])
        base = quadratic_heat.solve(**case, capacity_law=dict(reference_K=[300]*2,
            slope_J_m3K2=[.5,.25], range_K=[[298,320]]*2),
            conductivity_law=dict(reference_K=[300]*2, slope_W_mK2=[.01,-.01],
                                  range_K=[[298,320]]*2))
        trial = quadratic_heat.solve(**case,
            capacity_law=dict(tables=[dict(temperature_K=[298,320], capacity_J_m3K=c)
                                      for c in ([1,12],[2.5,8])]),
            conductivity_law=dict(tables=[dict(temperature_K=[298,320], conductivity_W_mK=k)
                                          for k in ([.98,1.2],[2.02,1.8])]))
        for key in ("temperature_K", "mid_temperature_K"):
            np.testing.assert_allclose(trial[key], base[key], rtol=0, atol=1e-10)

    def test_table_interior(self):
        from os_physics._quadratic_tables import _check
        # T = 304 - 4 sum(lambda_i**2). Peak at centroid, 303 K.
        t = np.array([[300.]*4+[302.]*6])
        np.testing.assert_array_equal(_check(t, 290, 302.9), [0])
        self.assertEqual(len(_check(t, 290, 303.1)), 0)

    def test_nonmatching_heat(self):
        a, b = self.model["tetrahedra"][:3], self.model["tetrahedra"][3:]
        model = dict(self.model, nodes_m=np.vstack((self.model["nodes_m"],
                     [[.5,.5,1],[.5,.5,2]])),
                     tetrahedra=np.vstack((a, np.where(b==8,12,np.where(b==11,13,b)),
                                              np.where(b==7,12,np.where(b==10,13,b)))),
                     material_ids=[0]*3+[1]*6, generation_W_m3=[2.]*3+[0.]*6,
                     contacts=[dict(faces=[[3,4,5]], other=[[6,12,7],[6,8,12]],
                                    h_W_m2K=2, nonmatching=True)])
        result = quadratic_heat.solve(**model,
            baths=[dict(faces=[[9,10,13],[9,13,11]], h_W_m2K=1, bath_K=300)])
        row = result["history"][0]
        self.assertAlmostEqual(row["contact_coverage"]["0"]["area_m2"], .5)
        self.assertAlmostEqual(row["contact_W"][0], 1.)
        edges = np.array(result["mid_edges"])
        z = model["nodes_m"][edges, 2].mean(axis=1)
        np.testing.assert_allclose(result["mid_temperature_K"],
            np.where(edges[:,0] < 6, 305-z*z, 304-z), rtol=0, atol=1e-11)

        # Translate by half the base edge. A quarter of each patch remains.
        model["nodes_m"][6:, 0] += .5
        model.update(initial_K=300, capacity_J_m3K=[2,3], times_s=[0,.2,1])
        with self.assertRaisesRegex(ValueError, "incomplete coverage"):
            quadratic_heat.solve(**model)
        contact = model["contacts"][0]
        contact.update(overlap_m2=.125)
        r = quadratic_heat.solve(**model)
        flux = 0.
        for row, dt in zip(r["history"], [.2,.8]):
            self.assertAlmostEqual(row["contact_coverage"]["0"]["uncovered_b_m2"], .375)
            self.assertAlmostEqual(row["storage_W"], 1.)
            flux += dt*row["contact_W"][0]
        self.assertGreater(flux, 0)
        self.assertAlmostEqual(sum(r["moments"]["cell_mean_K"][3:])*3/12, flux)
        from tempfile import TemporaryDirectory
        from os_physics import field_store
        model.update(capacity_law=dict(tables=[dict(temperature_K=[290,300.2,315],
                     capacity_J_m3K=c) for c in ([1,2,2.1],[2,3,2.9])]),
                     conductivity_law=dict(tables=[dict(temperature_K=[290,300.1,315],
                     conductivity_W_mK=k) for k in ([2,1,1.5],[2,2,3])]))
        expected = quadratic_heat.solve(**model)
        with TemporaryDirectory() as root:
            path = root+"/pair"
            kw = dict(model, frame="mesh", source="synthetic", revision="test")
            quadratic_heat.journal(path, **dict(kw, times_s=[0,.2]))
            quadratic_heat.journal(path, resume=True, **kw)
            np.testing.assert_array_equal(field_store.array(path+"/step-000000001","temperature"),
                expected["temperature_K"]+expected["mid_temperature_K"])
        contact.update(overlap_m2=.25)
        with self.assertRaisesRegex(ValueError, "check overlap"):
            quadratic_heat.solve(**model)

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

    def test_stream_intervals(self):
        from tempfile import TemporaryDirectory
        from os_physics import field_store
        case = dict(self.model, initial_K=300, times_s=[0,1,3], capacity_J_m3K=[1,2])
        with TemporaryDirectory() as root:
            path = root+"/thermal"
            quadratic_heat.stream(path, frame="bench", source="pair", revision="local",
                                  block_rows=2, **case)
            def read(name):
                return field_store.array(path, name)
            np.testing.assert_allclose(read("input"), [1,2])
            np.testing.assert_allclose(read("stored"), [1,2])
            np.testing.assert_allclose(read("imbalance"), 0., atol=1e-12)
            for j in (0,1):
                expected = quadratic_heat.solve(**dict(case, times_s=case["times_s"][:j+2]))
                temp = expected["temperature_K"]+expected["mid_temperature_K"]
                np.testing.assert_allclose(read("temperature").reshape(2,-1)[j], temp)
                self.assertAlmostEqual(read("peak")[j], max(temp))
                np.testing.assert_allclose(read("cell_mean").reshape(2,-1)[j],
                                           300+np.array(expected["moments"]["cell_mean_K"]))

    def test_journal(self):
        from tempfile import TemporaryDirectory
        from os_physics import field_store
        case = dict(self.model, initial_K=300, capacity_J_m3K=[1,2])
        kw = dict(case, frame="bench", source="pair", revision="local")

        def interrupted():
            yield 0
            yield 1
            raise RuntimeError("stop")

        with TemporaryDirectory() as root:
            path = root+"/heat"
            with self.assertRaisesRegex(RuntimeError, "stop"):
                quadratic_heat.journal(path, times_s=interrupted(), **kw)
            with self.assertRaisesRegex(ValueError, "prefix"):
                quadratic_heat.journal(path, times_s=[0,2], resume=True, **kw)
            result = quadratic_heat.journal(path, times_s=iter([0,1,3]), resume=True, **kw)
            self.assertEqual(result, dict(completed=2, time_s=3))
            expected = quadratic_heat.solve(**case, times_s=[0,1,3])
            np.testing.assert_array_equal(field_store.array(path+"/step-000000001","temperature"),
                expected["temperature_K"]+expected["mid_temperature_K"])
            with self.assertRaisesRegex(ValueError, "changed"):
                quadratic_heat.journal(path, times_s=[0,1,3], resume=True, **dict(kw,initial_K=310))
            with open(path+"/step-000000000/row.json","a") as f:
                f.write(" ")
            with self.assertRaisesRegex(ValueError, "checksum"):
                quadratic_heat.journal(path, times_s=[0,1,3,4], resume=True, **kw)

    def test_switched_loads(self):
        from tempfile import TemporaryDirectory
        from os_physics import field_store
        case = dict(self.model, initial_K=300, capacity_J_m3K=[1,2])
        loads = [{}, dict(generation_W_m3=0, contacts=[],
                         fluxes=[dict(faces=[[0,1,2]], inward_W_m2=4)]),
                 dict(generation_W_m3=0, baths=[dict(faces=[[9,10,11]], bath_K=290, h_W_m2K=1)])]
        times = [0,1,3,4]
        r = quadratic_heat.solve(**case, loads=loads, times_s=times)
        self.assertEqual(r["history"][1]["contact_W"], [])
        self.assertGreater(r["history"][2]["bath_W"][0], 0)
        kw = dict(case, frame="bench", source="pair", revision="local")
        with TemporaryDirectory() as root:
            quadratic_heat.stream(root+"/all", **kw, times_s=times, loads=loads)
            np.testing.assert_allclose(field_store.array(root+"/all","input"), [1,4,0])
            np.testing.assert_allclose(field_store.array(root+"/all","imbalance"), 0, atol=1e-12)
            path = root+"/run"
            quadratic_heat.journal(path, **kw, times_s=times[:3], loads=iter(loads[:2]))
            with self.assertRaisesRegex(ValueError, "load prefix"):
                quadratic_heat.journal(path, **kw, times_s=times, loads=[{}]*3, resume=True)
            quadratic_heat.journal(path, **kw, times_s=times, loads=iter(loads), resume=True)
            np.testing.assert_array_equal(field_store.array(path+"/step-000000002","temperature"),
                                          r["temperature_K"]+r["mid_temperature_K"])
        for invalid in (loads[:2], loads+[{}], [{}, {"reference_K":290}, {}]):
            with self.assertRaises(ValueError):
                quadratic_heat.solve(**case, loads=invalid, times_s=times)

    def test_tensor_manufactured(self):
        # T = 303-z. kzz = 2 + 0.5*(T-300), so div(q) = -0.5.
        case = dict(self.model, conductivity_W_mK=[np.diag([4,3,2])]*2,
                    conductivity_law=dict(reference_K=[300]*2, range_K=[[299,310]]*2,
                        slope_W_mK2=[[[0,.02,0],[.02,0,0],[0,0,.5]]]*2),
                    generation_W_m3=-.5, contacts=[],
                    fluxes=[dict(faces=[[0,1,2]], inward_W_m2=3.5),
                            dict(faces=[[6,7,8]], inward_W_m2=3)],
                    baths=[dict(faces=[[3,4,5]], bath_K=299, h_W_m2K=1),
                           dict(faces=[[9,10,11]], bath_K=298.5, h_W_m2K=1)])
        result = quadratic_heat.solve(**case)
        z = case["nodes_m"][:,2]
        np.testing.assert_allclose(result["temperature_K"], 303-z, atol=1e-10, rtol=0)
        np.testing.assert_allclose(result["mid_temperature_K"],
                                   303-z[result["mid_edges"]].mean(axis=1), atol=1e-10, rtol=0)
        self.assertLess(result["history"][0]["last_update_K"],1e-10)
        case["conductivity_law"]["range_K"] = [[299,302]]*2
        with self.assertRaisesRegex(ValueError, "outside"):
            quadratic_heat.solve(**case)

    def test_rotate_tensor_pulse(self):
        matrix = np.diag([1.,2.,3.])
        slope = np.diag([.1,.2,.3])
        rotation = np.array([[.6,0,.8],[0,1,0],[-.8,0,.6]])
        def run(R):
            return quadratic_heat.solve(**dict(self.model, nodes_m=self.model["nodes_m"] @ R.T,
                conductivity_W_mK=[R @ matrix @ R.T]*2, initial_K=300, times_s=[0,1,2],
                capacity_J_m3K=[1,2], loads=[{}, dict(generation_W_m3=0)],
                conductivity_law=dict(reference_K=[300]*2, range_K=[[295,310]]*2,
                                      slope_W_mK2=[R @ slope @ R.T]*2)))
        baseline, rotated = run(np.eye(3)), run(rotation)
        for key in ("temperature_K","mid_temperature_K"):
            np.testing.assert_allclose(baseline[key], rotated[key], rtol=0, atol=1e-10)
        for row in rotated["history"]:
            self.assertAlmostEqual(row["imbalance_W"], 0, places=11)
