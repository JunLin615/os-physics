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
