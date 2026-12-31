import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from os_physics import solve
from os_physics.export import write_vtk

try:
    import meshio
except ImportError:
    meshio = None


def example(kind):
    path = Path(__file__).resolve().parents[1] / "examples" / f"{kind}.json"
    return json.loads(path.read_text())


def read_array(lines, header, count):
    start = lines.index(header) + 1
    if header.startswith("SCALARS"):
        assert lines[start] == "LOOKUP_TABLE default"
        start += 1
    return np.loadtxt(lines[start:start+count], ndmin=2)


class ExportTests(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.path = Path(directory.name) / "check.vtk"

    def test_assembly(self):
        case = example("assembly")
        case["metadata"] = {"source": "合成"}
        out = solve(case)
        write_vtk(self.path, case, out, display_scale=100)
        lines = self.path.read_text(encoding="ascii").splitlines()
        self.assertEqual(lines[3], "DATASET UNSTRUCTURED_GRID")
        size = int(lines[5].split()[2])
        info = json.loads(bytes(int(v) for v in lines[6:6+size]))
        self.assertEqual(info["metadata"], case["metadata"])
        self.assertEqual(info["frame"], "bench")
        self.assertEqual(info["display_scale"], 100)
        nodes = np.array(case["structure"]["nodes_m"])
        u = np.array(out["structure"]["displacement_m"])
        np.testing.assert_allclose(read_array(lines, "POINTS 4 double", 4), nodes + 100*u)
        for name, expected in [("reference_m", nodes), ("displacement_m", u),
                               ("deformed_m", nodes + u)]:
            np.testing.assert_allclose(read_array(lines, f"VECTORS {name} double", 4), expected)
        np.testing.assert_allclose(read_array(lines, "SCALARS temperature_K double 1", 4)[:, 0],
                                   out["temperature_K"])
        np.testing.assert_array_equal(read_array(lines, "CELLS 1 5", 1), [[4, 0, 1, 2, 3]])
        self.assertEqual(read_array(lines, "CELL_TYPES 1", 1).item(), 10)

    def test_tensor(self):
        case = example("solid")
        out = solve(case)
        # Synthetic sentinel values expose swapped or doubled shear components.
        out["stress_Pa"] = [[1, 2, 3, 4, 5, 6]]
        write_vtk(self.path, case, out)
        lines = self.path.read_text().splitlines()
        np.testing.assert_array_equal(read_array(lines, "TENSORS stress_Pa double", 3),
                                      [[1, 4, 6], [4, 2, 5], [6, 5, 3]])
        np.testing.assert_array_equal(read_array(lines, "POINTS 4 double", 4), case["nodes_m"])
        self.assertIn("SCALARS delta_K double 1", lines)
        self.assertNotIn("SCALARS temperature_K double 1", lines)
        with self.assertRaises(FileExistsError):
            write_vtk(self.path, case)

    def test_invalid(self):
        case = example("solid")
        with self.assertRaises(ValueError):
            write_vtk(self.path, case, display_scale=float("nan"))
        with self.assertRaises(ValueError):
            write_vtk(self.path, case, dict(solve(case), frame="different"))
        self.assertFalse(self.path.exists())

    @unittest.skipIf(meshio is None, "optional independent meshio reader")
    def test_meshio(self):
        case = example("assembly")
        out = solve(case)
        write_vtk(self.path, case)
        mesh = meshio.read(self.path)
        np.testing.assert_array_equal(mesh.cells_dict["tetra"], case["structure"]["tetrahedra"])
        np.testing.assert_allclose(mesh.point_data["temperature_K"].ravel(), out["temperature_K"])
        np.testing.assert_allclose(mesh.point_data["displacement_m"], out["structure"]["displacement_m"])
        np.testing.assert_allclose(mesh.cell_data_dict["flux_W_m2"]["tetra"], out["flux_W_m2"])

    def test_quadratic_shared_face(self):
        case = example("solid")
        case.update(order=2, tetrahedra=[[0, 1, 2, 3], [0, 2, 1, 4]],
                    material_ids=[0, 0], delta_K=[0, 10, 20, 30, 40])
        case["nodes_m"].append([0, 0, -.01])
        out = solve(case)
        write_vtk(self.path, case, out)
        lines = self.path.read_text().splitlines()
        np.testing.assert_array_equal(read_array(lines, "CELLS 2 22", 2),
                                      [[10, 0, 1, 2, 3, 5, 9, 6, 7, 10, 12],
                                       [10, 0, 2, 1, 4, 6, 9, 5, 8, 13, 11]])
        np.testing.assert_array_equal(read_array(lines, "CELL_TYPES 2", 2), [[24], [24]])
        u = read_array(lines, "VECTORS displacement_m double", 14)
        np.testing.assert_allclose(u[5:], out["mid_displacement_m"])
        self.assertGreater(np.linalg.norm(u[5] - (u[0]+u[1])/2), 1e-9)
        np.testing.assert_allclose(read_array(lines, "VECTORS reaction_N double", 14)[5:],
                                   out["mid_reaction_N"])
        self.assertEqual(read_array(lines, "SCALARS delta_K double 1", 14)[5, 0], 5)

    def test_quadratic_transient_power(self):
        case = example("assembly")
        case["structure"]["order"] = 2
        case.update(times_s=[0, .001], power_scale=[.5], capacity_J_m3K=[1e6],
                    initial_K=[300]*4)
        write_vtk(self.path, case)
        lines = self.path.read_text().splitlines()
        powers = read_array(lines, "SCALARS nodal_power_W double 1", 10)
        self.assertAlmostEqual(powers.sum(), .5)
        self.assertTrue((powers[4:] == 0).all())

    @unittest.skipIf(meshio is None, "optional independent meshio reader")
    def test_meshio_quadratic(self):
        case = example("assembly")
        case["structure"]["order"] = 2
        out = solve(case)
        write_vtk(self.path, case, out, display_scale=20)
        mesh = meshio.read(self.path)
        ids = mesh.cells_dict["tetra10"][0]
        v = mesh.point_data["reference_m"][ids]
        for mid, (i, j) in enumerate([(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)], 4):
            np.testing.assert_allclose(v[mid], (v[i] + v[j])/2)
        temp = mesh.point_data["temperature_K"].ravel()[ids]
        np.testing.assert_allclose(temp[4:], [382.5, 382.5, 360, 330, 352.5, 330])
        np.testing.assert_allclose(mesh.points[ids], v + 20*mesh.point_data["displacement_m"][ids])

    @unittest.skipIf(meshio is None, "optional independent meshio reader")
    def test_loaded_snapshot(self):
        from benchmarks.stop_cycle import cycle
        case = cycle(0,0)
        result = solve(case)
        write_vtk(self.path,case,result,snapshot_index=2,display_scale=100)
        mesh = meshio.read(self.path)
        load = mesh.point_data["stop_nodal_N"]
        support = result["anchors"]["right"]["stop_history"][2]
        np.testing.assert_allclose(load.sum(axis=0),support["force_N"])
        moment = np.cross(mesh.point_data["reference_m"],load).sum(axis=0)
        np.testing.assert_allclose(moment,support["moment_Nm"])
        np.testing.assert_allclose(mesh.point_data["temperature_K"],310.)
        self.assertAlmostEqual(mesh.cell_data_dict["elastic_energy_J"]["tetra10"].sum(),
                               .5*support["force_N"][0]**2/3.5e8,places=13)

    def test_early_power(self):
        case = example("thermal_parts")
        t = case["thermal"]
        del t["illuminated"]
        t.update(absorption=None,additional_sources=dict(cooler=dict(power_scale=[1,0],
                 surface_flux=dict(anchor="heater",source="synthetic",inward_W_m2=-10000))),
                 times_s=[0,.1,.2],initial_K=300,capacity_J_m3K=dict(A=1e6,B=2e6))
        write_vtk(self.path,case,snapshot_index=1)
        lines = self.path.read_text().splitlines()
        count = int(next(s for s in lines if s.startswith("POINTS")).split()[1])
        self.assertAlmostEqual(read_array(lines,"SCALARS nodal_power_W double 1",count).sum(),-1.)
        info = json.loads(bytes(int(v) for v in lines[6:6+int(lines[5].split()[2])]))
        self.assertEqual(info["metadata"]["part_names"],["base","tip"])
        self.assertAlmostEqual(info["source_W"]["cooler"],-1.)
        self.assertEqual(info["time_s"],.1)
        initial = self.path.with_name("zero.vtk")
        write_vtk(initial,case,snapshot_index=0)
        self.assertNotIn("nodal_power_W",initial.read_text())
        with self.assertRaisesRegex(ValueError,"snapshot"):
            write_vtk(self.path.with_name("missing.vtk"),case,solve(case),snapshot_index=1)


class Render(unittest.TestCase):
    def test_recover_physical_hit(self):
        from os_physics import export
        face = dict(frame="lab",points_m=[[0,0,0],[.001,0,0],[0,.001,0]],triangles=[[0,1,2]],
                    history=[dict(time_s=2,displacement_m=[[0,0,1e-6]]*3,
                                  temperature_K=[300,301,302])])
        packet = export.render_faces(dict(pad=face),0,source="synthetic",magnification=100)
        hit = dict(id="pad",triangle=0,weights=[.7,.1,.2],mesh_point_mm=[.1,.2,.1])
        result = export.render_hit(packet,hit)
        self.assertAlmostEqual(result["temperature_K"],300.5)
        self.assertAlmostEqual(result["deformed_m"][2],1e-6)
        with self.assertRaisesRegex(ValueError,"match"):
            export.render_hit(packet,dict(hit,mesh_point_mm=[.1,.2,.001]))

    def test_quadratic_pick(self):
        from os_physics import export
        x = [[0,0,0],[.001,0,0],[0,.001,0]]
        # T=300+4xy and u_z=x² µm in mm coordinates, with different edge orders.
        heat = dict(mid_edges=[[1,2],[0,1],[2,0]], temperature_K=[300]*3,
                    mid_temperature_K=[301,300,300])
        solid = dict(mid_edges=[[0,1],[0,2],[1,2]], displacement_m=[[0,0,z] for z in [0,1e-6,0]],
                     mid_displacement_m=[[0,0,z] for z in [2.5e-7,0,2.5e-7]])
        packet = export.render_quadratic(x,[[0,1,2]],frame="lab",source="synthetic",
                                         heat=heat,solid=solid,magnification=100)
        for i in range(4):
            obj = packet["scene"]["objects"][0]
            pt = np.array(obj["vertices"])[obj["triangles"][i]].mean(axis=0)
            hit = dict(id="surface",triangle=i,weights=[1/3]*3,mesh_point_mm=pt)
            r = export.render_hit(packet,hit)
            self.assertAlmostEqual(r["temperature_K"],300+4*pt[0]*pt[1])
            self.assertAlmostEqual(r["displacement_m"][2]*1e6,pt[0]**2)
