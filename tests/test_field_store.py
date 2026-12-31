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

    def test_record_diagnostics(self):
        left = {"a/b": [1, True, "slip", None, 1e-22, 10., 0, 2**63, None]}
        right = {"a/b": [True, False, "open", 0., 0., 11., 0., -2**63]}
        g = field_store.compare_json(left, right, limit=1)["groups"]
        self.assertEqual(g["discrete"], dict(count=2, examples=[
            dict(path=["a/b", 1], left=True, right=False)]))
        self.assertEqual(g["type"]["count"], 3)
        self.assertEqual(g["float"]["largest"]["path"], ["a/b", 5])
        self.assertEqual(g["float"]["examples"][0]["left"], 1e-22)
        self.assertEqual(g["integer"]["largest"]["absolute"], 2**64)
        self.assertEqual(g["missing"]["examples"][0]["side"], "right")
        self.assertTrue(field_store.compare_json(left, left)["equal"])
        huge = field_store.compare_json([1e308], [-1e308])
        self.assertTrue(huge["groups"]["float"]["largest"]["overflow"])
        with self.assertRaises(ValueError):
            field_store.compare_json({}, {"extra": float("nan")})

    def test_verified_registration(self):
        from copy import deepcopy
        a = dict(frame="bench", nodes_m=[[0,0,0], [1,0,0], [0,1,0], [0,0,1], [0,0,-1]],
                 tetrahedra=[[0,1,2,3], [0,2,1,4]])
        b = dict(a, nodes_m=a["nodes_m"][::-1], tetrahedra=[[0,3,4,2], [3,2,1,4]])
        for key, data in (("cells", [3.,7.]), ("nodes", [1.,2.,3.,4.,5.])):
            x = dict(mesh=a, name="temperature", unit="K", values=data)
            y = dict(x, mesh=b, values=data[::-1])
            r = field_store.compare_registered(x, y, location=key)
            self.assertTrue(r["equal"])
            y["values"][0] += .1
            r = field_store.compare_registered(x, y, location=key)
            self.assertEqual(r["groups"]["float"]["largest"]["path"], [len(data)-1])
        b["tetrahedra"][0][1] = 1
        with self.assertRaisesRegex(ValueError, "unmatched cells"):
            field_store.register(a, b)
        pair = examples.load("analysis/chart_pair")["solid_path"]["structure"]
        with self.assertRaisesRegex(ValueError, "ambiguous"):
            field_store.register(pair, pair)
        pair["node_ids"] = list(map(str, range(16)))
        self.assertEqual(field_store.register(pair, deepcopy(pair))["nodes"], list(range(16)))

    def test_volume_blocks(self):
        result = dict(x=[[0,0,0],[1,0,0],[0,1,0],[0,0,1],[.5,0,0]],
                      t=[[0,4,2,3],[4,1,2,3]], q=[0,12,0,0,6], f=[[1,-1],[4,2]])
        fields = {k:dict(path=k, unit=u, dtype="int64" if k=="t" else "float64")
                  for k,u in zip(result, ["m","index","W/m3","N/m3"])}
        field_store.write(self.root, result, fields, **self.info)
        for block in (1, 2):
            r = field_store.integrate_volume(self.root, "x", "t", "q", "nodes", block_rows=block)
            self.assertAlmostEqual(r["integral"], .5)
            np.testing.assert_allclose(r["first_moment"], [.2,.1,.1])
            r = field_store.integrate_volume(self.root, "x", "t", "f", "cells", start=1, block_rows=block)
            np.testing.assert_allclose(r["integral"], [4/12,2/12])
            np.testing.assert_allclose(r["first_moment"][0], np.array([4,2])*.375/12)


class DirectBlocks(unittest.TestCase):
    def test_interleaved(self):
        data = dict(x=np.vstack([np.zeros(3),np.eye(3)]), t=[[0,1,2,3]], q=[0.,12.,0.,0.])
        fields = {k:dict(path=k, unit=u, dtype="int64" if k=="t" else "float64")
                  for k,u in zip(data, ["m","index","W/m3"])}
        specs = {k:dict(v, shape=np.shape(data[k])) for k,v in fields.items()}
        info = dict(frame="lab", source="synthetic", revision="local")
        with TemporaryDirectory() as root:
            a,b = Path(root)/"a", Path(root)/"b"
            chunks = ((k,i,value[i:i+2]) for i in (0,2)
                      for k,value in data.items() if i < len(value))
            self.assertEqual(field_store.write_blocks(a, specs, chunks, **info),
                             field_store.write(b, data, fields, **info))
            self.assertTrue(field_store.compare(a,b)["fields_equal"])
            result = field_store.integrate_volume(a,"x","t","q","nodes")
            self.assertAlmostEqual(result["integral"], .5)

    def test_bad_stream_has_no_manifest(self):
        for offset, chunk in [(0,[1]), (1,[1]), (0,[1.,2.]), (0,[1,2,3]), (0,[[1,2]])]:
            with TemporaryDirectory() as root:
                d = Path(root)/"field"
                with self.assertRaises(ValueError):
                    field_store.write_blocks(d, dict(t=dict(path="t", unit="index",
                        shape=[2], dtype="int64")), [("t",offset,chunk)],
                        frame="lab", source="synthetic", revision="local")
                self.assertFalse((d/"manifest.json").exists())


class DynamicJournal(unittest.TestCase):
    def test_variable_rows(self):
        from tempfile import TemporaryDirectory
        from os_physics import field_store as fs
        spec = dict(fields=dict(t=dict(path="T",unit="K",dtype="float64")),
                    frame="lab", revision="v", source="synthetic", case={"mesh":"adaptive"})
        with TemporaryDirectory() as d:
            root = d+"/fields"
            j = fs.Journal(root, **spec)
            j.append(dict(time_s=0,T=[301]))
            with self.assertRaises(ValueError):
                j.append(dict(time_s=0,T=[302]))
            with self.assertRaises(ValueError):
                j.append(dict(time_s=.3,T=[float("nan")]))
            j = fs.Journal(root, resume=True, **spec)
            self.assertEqual(j.count,1)
            path = j.append(dict(time_s=.4,T=[300,302]))
            self.assertEqual(fs.array(path,"t").tolist(),[300,302])
            self.assertEqual(j.read(0)["T"], [301])
            with self.assertRaisesRegex(ValueError,"changed"):
                fs.Journal(root, resume=True, **dict(spec,revision="w"))
            with (path/"row.json").open("a") as f:
                f.write(" ")
            with self.assertRaisesRegex(ValueError,"checksum"):
                fs.Journal(root, resume=True, **spec)

    def test_bench_append_interrupt(self):
        from tempfile import TemporaryDirectory
        from pathlib import Path
        from unittest.mock import patch
        from os_physics import field_store as fs
        spec = dict(fields=dict(t=dict(path="T",unit="K",dtype="float64")),
                    frame="lab",revision="v",source="synthetic",case={"analysis":"bench_stream"})
        with TemporaryDirectory() as d:
            root = Path(d)/"fields"
            j = fs.Journal(root,**spec)
            j.append(dict(time_s=1,T=[301]))
            with patch.object(Path,"rename",side_effect=KeyboardInterrupt), self.assertRaises(KeyboardInterrupt):
                j.append(dict(time_s=2,T=[302]))
            j = fs.Journal(root,resume=True,_trusted_steps=1,**spec)
            self.assertEqual(j.count,1)
            j.append(dict(time_s=2,T=[302]))
            self.assertEqual(fs.Journal(root,resume=True,_trusted_steps=1,**spec).time_s,2)
            (root/"bench-next.json").rename(root/"unused")
            self.assertEqual(fs.Journal(root,resume=True,_trusted_steps=1,**spec).count,2)
