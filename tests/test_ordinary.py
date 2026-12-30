from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from benchmarks.ordinary import run, split, verify


class Ordinary(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.paths = [Path(temporary.name)/str(i) for i in range(2)]

    def test_round_trip(self):
        class One(unittest.TestCase):
            def test_first(self):
                pass

            def test_second(self):
                pass

        class Two(One):
            __module__ = "other"

        groups = split([One("test_first"),Two("test_first"),One("test_second")],2)
        self.assertEqual(list(map(len,groups)),[2,1])
        header = dict(revision="clean")
        for i,(group,path) in enumerate(zip(groups,self.paths)):
            with path.open("x") as stream:
                self.assertTrue(run(group,dict(header,index=i),stream,StringIO()))
        verify(groups,header,self.paths[::-1])
        for paths in (self.paths[:1],self.paths*2):
            with self.assertRaises(ValueError):
                verify(groups,header,paths)
        with self.assertRaises(ValueError):
            verify(groups,dict(revision="changed"),self.paths)
        lines = self.paths[0].read_text().splitlines()
        for change in (lines[:-1],lines[:1]+lines[2:],lines[:2]+lines[1:]):
            self.paths[0].write_text("\n".join(change))
            with self.assertRaises(ValueError):
                verify(groups,header,self.paths)

    def test_not_success(self):
        class Example(unittest.TestCase):
            def test_skip(self):
                self.skipTest("optional")

            def test_error(self):
                raise RuntimeError("failure")

            @unittest.expectedFailure
            def test_expected(self):
                self.fail()

        for method in ("test_skip","test_error","test_expected"):
            with self.paths[0].open("w") as stream:
                group = [Example(method)]
                self.assertFalse(run(group,dict(index=0),stream,StringIO()))
            with self.assertRaises(ValueError):
                verify([group],{},self.paths[:1])
        with self.assertRaises(ValueError):
            split([Example("test_skip")]*2,1)
        with self.assertRaises(ValueError):
            split([],1)
