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

    def test_block_comparison(self):
        other = self.root.parent/"other"
        fields = dict(ids=dict(path="ids", unit="index", dtype="int64"),
                      u=dict(path="u", unit="m", dtype="float64"))
        data = dict(ids=[-2**63, 2, 3], u=[[0.,0.],[1.,2.],[3.,4.],[5.,6.]])
        field_store.write(self.root, data, fields, **self.info)
        data["ids"][0] = 2**63-1
        data["u"][0][1] = 1e-22
        data["u"][3][0] = 7.
        field_store.write(other, data, fields, **dict(self.info, revision="later"))
        parts = list(field_store.blocks(self.root, "u", start=1, stop=4, block_rows=2))
        self.assertEqual([(i,len(block)) for i,block in parts], [(1,2),(3,1)])
        report = field_store.compare(self.root, other, block_rows=2)
        self.assertFalse(report["fields_equal"])
        self.assertEqual(report["fields"]["ids"]["largest"]["absolute"], 2**64-1)
        displacement = report["fields"]["u"]
        self.assertEqual(displacement["first"]["index"], [0,1])
        self.assertEqual(displacement["largest"]["index"], [3,0])
        self.assertEqual(displacement["changed"], 2)
        self.assertTrue(field_store.compare(other, other)["fields_equal"])

    def test_field_alignment(self):
        other = self.root.parent/"other"
        fields = dict(u=dict(path="u", unit="m", dtype="float64"))
        field_store.write(self.root, dict(u=[1]), fields, **self.info)
        fields["u"]["unit"] = "mm"
        field_store.write(other, dict(u=[1]), fields, **dict(self.info, frame="fixture"))
        self.assertEqual(field_store.compare(self.root, other)["fields"]["u"]["incompatible"],
                         ["unit","frame"])
        with self.assertRaisesRegex(ValueError, "range"):
            list(field_store.blocks(other, "u", stop=2))
