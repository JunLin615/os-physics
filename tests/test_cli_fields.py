from pathlib import Path
import json
import subprocess
import sys
import tempfile
import unittest


class FieldCLI(unittest.TestCase):
    def test_roundtrip(self):
        with tempfile.TemporaryDirectory() as folder:
            spec = Path(folder)/"fields.json"
            store = str(Path(folder)/"bar")
            path = "layers/fine/fields/temperature_K"
            options = dict(revision="trial", fields=dict(
                T=dict(path=path, unit="K", dtype="float64")))
            spec.write_text(json.dumps(options))
            cli = [sys.executable, "-m", "os_physics"]
            solve = cli + ["--run-example", "mesh_project", "--store", store, str(spec)]
            value = json.loads(subprocess.check_output(solve + ["--fields", path]))[path]
            record = json.loads(subprocess.check_output(cli + ["--rows", store, "T", "1", "3"]))
            self.assertEqual(record["rows"], value[1:3])
            self.assertEqual(record["frame"], "bench")
            self.assertEqual(record["spec"]["unit"], "K")
            spec.write_text(json.dumps(dict(options, frame="other")))
            rejected = subprocess.run(solve, capture_output=True)
            self.assertNotEqual(rejected.returncode, 0)
            self.assertIn(b"frame differs", rejected.stderr)
