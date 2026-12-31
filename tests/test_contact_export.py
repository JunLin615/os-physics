import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from os_physics import examples
from os_physics.export import write_vtk, write_contact_vtk

try:
    import meshio
except ImportError:
    meshio = None


class ContactExport(unittest.TestCase):
    def test_guard(self):
        case = examples.load("surface_contact")
        result = examples.solve("surface_contact")
        with TemporaryDirectory() as root:
            path = Path(root)/"solid.vtk"
            with self.assertRaisesRegex(ValueError, "step"):
                write_vtk(path, case, result, snapshot_index=len(case["steps"]))
            write_vtk(path, case, result)
            with self.assertRaises(FileExistsError):
                write_contact_vtk(path, result, 0)
            with self.assertRaisesRegex(ValueError, "step"):
                write_contact_vtk(path, result, -1)

    @unittest.skipIf(meshio is None, "optional meshio")
    def test_tagged(self):
        mount = examples.solve("workflow/contact_scan")["steps"]["mount"]["fields"]
        case, result = mount["case"], mount["result"]
        step = result["history"][1]
        with TemporaryDirectory() as root:
            solid, samples = Path(root)/"solid.vtk", Path(root)/"contact.vtk"
            write_vtk(solid, case, result, display_scale=100, snapshot_index=1)
            write_contact_vtk(samples, result, 1)
            grid, cloud = meshio.read(solid), meshio.read(samples)
            headers = [path.read_text().splitlines() for path in (solid, samples)]
        fields = grid.point_data
        np.testing.assert_allclose(grid.points, fields["reference_m"]+100*fields["displacement_m"])
        np.testing.assert_allclose(fields["deformed_m"], step["structure"]["deformed_m"])
        np.testing.assert_array_equal(grid.cell_data["body_id"][0].ravel(), [0]*6+[1]*6)
        np.testing.assert_allclose(fields["temperature_K"].ravel(), step["temperature_K"])
        np.testing.assert_allclose(cloud.point_data["force_N"].sum(axis=0),
                                   step["resultants"][0]["force_N"], atol=1e-12)
        for lines in headers:
            count = int(lines[5].split()[2])
            info = json.loads(bytes(map(int, lines[6:6+count])))
            self.assertEqual(info["time_s"], 3.)
            self.assertEqual(info["step_index"], 1)
