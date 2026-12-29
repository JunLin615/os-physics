import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase, skipUnless

import numpy as np

from benchmarks.free_shoe import case
from os_physics import solve
from os_physics.export import write_stop_vtk

try:
    import meshio
except ImportError:
    meshio = None


class StopExport(TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)/"points.vtk"
        data = case(2, 2)
        data["thermal"]["stop_feedback"]["bath_K"] = [300., 315.]
        self.result = solve(data)

    def test_metadata_and_guards(self):
        for index in (-1, True, 2):
            with self.assertRaises(ValueError):
                write_stop_vtk(self.path, self.result, index)
        write_stop_vtk(self.path, self.result, 1)
        lines = self.path.read_text().splitlines()
        size = int(lines[5].split()[2])
        meta = json.loads(bytes(map(int, lines[6:6+size])))
        self.assertEqual(meta["frame"], "bench")
        self.assertEqual(meta["model_source"], self.result["source"])
        self.assertEqual([meta["start_s"], meta["end_s"]], [.5, 1.])
        self.assertLess(meta["heat_J"], 0)
        with self.assertRaises(FileExistsError):
            write_stop_vtk(self.path, self.result, 0)

    def test_reject_corrupt_input(self):
        fields = self.result["fields"]
        row = fields["intervals"][0]["stop_feedback"]
        for values in (row["sample_heat_J"], row["pressure_Pa"],
                       fields["stop_samples"]["area_weights_m2"]):
            i = int(np.argmax(row["pressure_Pa"]))
            old = values[i]
            values[i] *= 2
            with self.assertRaisesRegex(ValueError, "inconsistent"):
                write_stop_vtk(self.path, fields, 0)
            self.assertFalse(self.path.exists())
            values[i] = old

    @skipUnless(meshio, "optional meshio")
    def test_readback(self):
        write_stop_vtk(self.path, self.result, 1)
        mesh = meshio.read(self.path)
        fields = self.result["fields"]
        np.testing.assert_array_equal(mesh.points, fields["stop_samples"]["points_m"])
        self.assertEqual(len(mesh.cells_dict["vertex"]), len(mesh.points))
        a = {key: value.ravel() for key, value in mesh.point_data.items()}
        row = fields["intervals"][1]["stop_feedback"]
        self.assertAlmostEqual(a["area_weights_m2"] @ a["pressure_Pa"], row["compression_N"])
        self.assertAlmostEqual(a["sample_heat_J"].sum(), row["heat_J"])
        np.testing.assert_allclose(a["sample_heat_J"],
                                   .5*a["sample_conductance_W_K"]*(a["temperature_K"]-315))

    @skipUnless(meshio, "optional meshio")
    def test_signed_surface(self):
        from benchmarks.cut_shoe import case as cut
        result = solve(cut(2, 1))
        fields = result["fields"]
        self.assertNotIn("stop_samples", fields)
        row = fields["intervals"][0]["stop_feedback"]
        write_stop_vtk(self.path, result, 0)
        mesh = meshio.read(self.path)
        np.testing.assert_array_equal(mesh.cells_dict["triangle"], fields["stop_surface"]["faces"])
        scalars = {k: v.ravel() for k, v in mesh.point_data.items()}
        self.assertLess(scalars["signed_pressure_Pa"].min(), 0.)
        self.assertAlmostEqual(scalars["nodal_compression_N"].sum(), row["compression_N"])
        self.assertAlmostEqual(scalars["nodal_heat_J"].sum(), row["heat_J"])
        row["nodal_heat_J"][0] += .1
        with self.assertRaisesRegex(ValueError, "inconsistent"):
            write_stop_vtk(self.path.with_name("invalid.vtk"), fields, 0)
