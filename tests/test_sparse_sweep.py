import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.sparse_sweep import cantilever
from os_physics.base_response import sparse_sweep, sweep


class SparseSweep(unittest.TestCase):
    def test_against_dense(self):
        case = cantilever((2, 2, 1))
        args = case.copy()
        ids = args.pop("observe")
        dense = sweep(**args, counts=[36])
        with patch("os_physics.base_response.eigh", side_effect=AssertionError), \
             patch("numpy.linalg.solve", side_effect=AssertionError):
            r = sparse_sweep(**case)
        self.assertLess(max(r["max_residual_N"]), 1e-10)
        for key, values in dense["direct"].items():
            np.testing.assert_allclose(r["direct"][key], np.array(values)[:,ids],
                                       rtol=1e-9, atol=1e-18)
        self.assertEqual(r["observe"], ids)

    def test_cli(self):
        case = cantilever((1, 1, 1))
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "case.json"
            path.write_text(json.dumps(case))
            run = subprocess.run([sys.executable, "-m", "os_physics.base_response", str(path)],
                                 capture_output=True, text=True, check=True)
            self.assertEqual(json.loads(run.stdout), sparse_sweep(**case))

    def test_diagnostics(self):
        case = json.loads((Path(__file__).resolve().parents[1]/"studies/base_sweep.json").read_text())
        case.pop("counts")
        case["observe"] = [3]
        for change in (dict(observe=[]), dict(observe=[0,0]), dict(observe=[4]),
                       dict(structure=dict(case["structure"], fixed=[]), drive_Hz=[10]),
                       dict(mass_per_s=0, stiffness_s=0)):
            with self.assertRaises(ValueError):
                sparse_sweep(**dict(case, **change))
