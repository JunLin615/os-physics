from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from zipfile import ZipFile

from os_physics import examples, exchange, project


class Exchange(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)/"project.zip"

    def solid(self, **kwargs):
        exchange.write(self.path, examples.load("solid"), source="synthetic", revision="study",
                       readings={"displacement_m/0/0": dict(unit="m", absolute=1e-14)}, **kwargs)

    def test_project(self):
        self.solid(display_scale=30)
        self.assertTrue(exchange.check(self.path)["within"])
        with self.assertRaises(FileExistsError):
            self.solid()
        with ZipFile(self.path) as archive:
            record = project.loads(archive.read("exchange.json"))
        with ZipFile(self.path, "w") as archive:
            import json
            archive.writestr("exchange.json", json.dumps(record))
            archive.writestr("solid.vtk", "wrong file")
        report = exchange.check(self.path)
        self.assertFalse(report["within"])
        self.assertTrue(report["replay"]["within"])

    def test_workflow(self):
        exchange.write(self.path, examples.load("workflow/contact_scan"),
                       analysis="workflow", source="synthetic scan", revision="trial",
                       readings={"steps/mount/fields/result/history/1/input_J":
                                 dict(unit="J", absolute=1e-10)}, step="mount")
        report = exchange.check(self.path)
        self.assertTrue(report["within"])
        self.assertEqual(len(report["views"]), 6)
        self.assertAlmostEqual(next(iter(report["replay"]["readings"].values()))["current"], .8)

    def test_bad_request(self):
        with self.assertRaises(ValueError):
            self.solid(indices=[0, 0])
        self.assertFalse(self.path.exists())

    def test_pulse(self):
        import numpy as np
        exchange.write(self.path, examples.load("analysis/mount_modes"), analysis="import_contact",
                       pulse=True, indices=[0, 7], source="synthetic", revision="trial",
                       readings={"vibration/transient/7/von_mises_Pa/0":
                                 dict(unit="Pa", absolute=1e-5)})
        self.assertTrue(exchange.check(self.path)["within"])
        with ZipFile(self.path) as archive:
            lines = archive.read("solid-7.vtk").decode().splitlines()
            self.assertIn("VECTORS absolute_accel_m_s2 double", lines)
            self.assertIn("SCALARS state_id double 1",
                          archive.read("contact-7.vtk").decode().splitlines())
            fields = project.loads(archive.read("exchange.json"))["project"]["fields"]
        initial = fields["result"]["history"][1]["structure"]
        samples = fields["vibration"]["transient"]
        self.assertEqual(samples[0]["stress_Pa"], initial["stress_Pa"])
        index = lines.index("TENSORS stress_Pa double")+1
        stress = np.loadtxt(lines[index:index+3])
        # Recover the incremental gradient on the first tetrahedron independently.
        mesh = fields["case"]["structure"]
        nodes = mesh["tetrahedra"][0]
        x = np.asarray(mesh["nodes_m"])[nodes]
        u = np.asarray(samples[7]["relative_m"])[nodes]
        grad = np.linalg.solve(x[1:]-x[0], u[1:]-u[0])
        increment = 1e9*(grad+grad.T)/2  # nu=0
        a,b,c,d,e,f = initial["stress_Pa"][0]
        np.testing.assert_allclose(stress, increment+[[a,d,f],[d,b,e],[f,e,c]], atol=1e-7)
        deviator = stress-np.eye(3)*np.trace(stress)/3
        self.assertAlmostEqual(samples[7]["von_mises_Pa"][0], np.linalg.norm(deviator)*np.sqrt(1.5))
