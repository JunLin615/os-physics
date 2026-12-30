import json
import os
from pathlib import Path
import unittest
from unittest.mock import patch

from os_physics.project import _environment, record, replay


class Runtime(unittest.TestCase):
    def test_only_whitelisted_counts(self):
        with patch.dict(os.environ, {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "4",
                                     "MKL_NUM_THREADS": "not-a-number", "OTHER": "private"},
                        clear=True):
            result = _environment()
        self.assertEqual(result["thread_requests"], dict(OMP_NUM_THREADS=1,
                         OPENBLAS_NUM_THREADS=4, MKL_NUM_THREADS=None))
        self.assertTrue(result["mpmath"])
        self.assertNotIn("private", json.dumps(result))
        self.assertNotIn("not-a-number", json.dumps(result))

    def test_core_requests(self):
        with patch.dict(os.environ, {}, clear=True):
            self.assertEqual(_environment()["dispatch_requests"], {})
            for value, expected in [("SkylakeX", "skylakex"), ("HASWELL", "haswell"),
                                    ("private", None), ("", None)]:
                os.environ["OPENBLAS_CORETYPE"] = value
                self.assertEqual(_environment()["dispatch_requests"], {"OPENBLAS_CORETYPE": expected})

    def test_legacy_record(self):
        case = json.loads((Path(__file__).parents[1]/"studies/thermal_slopes.json").read_text())
        data = record(case, source="synthetic", revision="test", analysis="thermal_slopes",
                      readings={"threshold_K": dict(unit="K", absolute=0)})
        data["environment"] = {k: data["environment"][k] for k in ("python", "numpy", "scipy")}
        report = replay(data)
        self.assertTrue(report["within"])
        self.assertEqual(report["recorded_environment"], data["environment"])
        self.assertIn("mpmath", report["environment"])
