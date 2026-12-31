from tempfile import TemporaryDirectory
from pathlib import Path
import unittest

import numpy as np

from os_physics import examples, field_store


class Store(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)/"fields"
        self.info = dict(frame="mount", source="synthetic", revision="local", block_rows=3)

    def test_two_fields(self):
        result = examples.solve("workflow/blade_pulse")["steps"]["mount"]["fields"]
        path = "vibration/transient/1/relative_m"
        fields = dict(u=dict(path=path, unit="m", dtype="float64"),
                      cells=dict(path="case/structure/tetrahedra", unit="index", dtype="int64"))
        manifest = field_store.write(self.root, result, fields, **self.info)
        self.assertEqual(field_store.catalog(self.root), manifest)
        data = field_store.array(self.root, "u")
        self.assertFalse(data.flags.writeable)
        np.testing.assert_array_equal(data[2:5], result["vibration"]["transient"][1]["relative_m"][2:5])
        np.testing.assert_array_equal(field_store.array(self.root, "cells"),
                                      result["case"]["structure"]["tetrahedra"])
        with self.assertRaises(FileExistsError):
            field_store.write(self.root, result, fields, **self.info)

    def test_invalid_tail(self):
        with self.assertRaises(ValueError):
            field_store.write(self.root, dict(data=[0, 1, 2, 3.5]),
                              dict(ids=dict(path="data", unit="index", dtype="int64")), **self.info)
        self.assertFalse((self.root/"manifest.json").exists())
