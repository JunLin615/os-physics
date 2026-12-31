import json
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
import unittest

from os_physics import schedule_index as index, shutters


class Indexed(unittest.TestCase):
    def test_access_and_damage(self):
        with TemporaryDirectory() as root:
            path = Path(root)/"windows.db"
            index.build(path,"windows",(json.dumps([i,i+1]) for i in range(100000)))
            with sqlite3.connect(path) as db:
                db.execute("UPDATE blocks SET data=x'00' WHERE n=1")
            db.close()
            with index.indexed(path,"windows") as rows:
                self.assertEqual(rows[-1],[99999,100000])
                self.assertEqual(rows[0],[0,1])
                with self.assertRaisesRegex(ValueError,"damaged"):
                    rows[4096]
            with self.assertRaises(FileExistsError):
                index.build(path,"heat",['{"dt_s":1}'])

    def test_poses_and_heat(self):
        with TemporaryDirectory() as root:
            for kind,loader,lines in (
                    ("poses",shutters.pose_schedule,[json.dumps(dict(time_s=i,p="x"*40000)) for i in range(4)]),
                    ("heat",shutters.heat_schedule,['{"dt_s":1}', '{"dt_s":2,"power_factor":0}'])):
                path = Path(root)/kind
                index.build(path,kind,lines)
                with loader(lines) as reference, index.indexed(path,kind) as rows:
                    self.assertEqual(rows.identity,reference.identity)
                    for i in reversed(range(len(rows))):
                        self.assertEqual(rows[i],reference[i])
                    if kind=="heat":
                        self.assertEqual(rows.duration_s,3.)
                with self.assertRaises(ValueError), index.indexed(path,"windows"):
                    pass
