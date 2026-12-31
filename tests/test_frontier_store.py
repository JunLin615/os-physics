from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from os_physics import examples, frontier_store as store, study


class Storage(unittest.TestCase):
    def setUp(self):
        root = TemporaryDirectory()
        self.addCleanup(root.cleanup)
        self.path = Path(root.name)/"cases.sqlite"
        self.job = dict(base=examples.load("thermal"),designs={"good":{}, "bad":{"links/0/2":-1}},
                        scenarios={"on":{}},ranges={"power_W/0":[1,6,6]},
                        metrics={"T":dict(unit="K",goal="min",path="fields/temperature_K/0")})
        self.spec = dict(self.job,source="synthetic",revision="v1")

    def test_interruption(self):
        path = self.path
        self.assertEqual(store.advance(path,budget=2,**self.spec)["completed"],2)
        with self.assertRaises(FileExistsError):
            store.advance(path,**self.spec)
        with self.assertRaisesRegex(ValueError,"changed"):
            store.advance(path,resume=True,**dict(self.spec,revision="v2"))
        original = study._Grid.evaluate
        calls = []
        def solve(grid,i):
            calls.append(i)
            if i == 4:
                raise KeyboardInterrupt
            return original(grid,i)
        with patch.object(study._Grid,"evaluate",solve), self.assertRaises(KeyboardInterrupt):
            store.advance(path,resume=True,**self.spec)
        self.assertEqual(calls,[2,3,4])
        self.assertEqual(store.page(path,start=2)["next"],4)
        with self.assertRaisesRegex(ValueError,"incomplete"):
            store.report(path)
        self.assertEqual(store.advance(path,resume=True,**self.spec)["added"],8)
        direct = study.frontier(**self.job)
        with patch.object(study._Grid,"evaluate",side_effect=AssertionError):
            self.assertEqual(store.advance(path,resume=True,**self.spec)["added"],0)
            self.assertEqual(store.report(path),direct)
        self.assertIn("error",store.page(path,start=6,limit=1)["rows"][0]["result"])

    def test_local_integrity(self):
        store.advance(self.path,**self.spec)
        db = sqlite3.connect(self.path)
        self.addCleanup(db.close)
        with db:
            db.execute("UPDATE samples SET result='{}' WHERE idx=1")
        self.assertEqual(store.page(self.path,start=10)["next"],12)
        with self.assertRaisesRegex(ValueError,"checksum"):
            store.report(self.path)
