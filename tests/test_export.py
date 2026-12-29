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
