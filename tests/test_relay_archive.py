"""Restart after pruning, partial reads and independent solver / probe cache verification."""
from importlib.util import find_spec
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from os_physics import relay_archive as db, thermal_relay


class Archive(unittest.TestCase):
    def test_blocks(self):
        with TemporaryDirectory() as root:
            data = {"a":[{"b":[1,2,3,4,5]}]}
            key = db.store(root,db.pack(root,data,2))
            self.assertEqual(list(db.blocks(root,key,"a",0,"b")),[[1,2],[3,4],[5]])
            self.assertEqual(db.solution(root,key),data)
            with self.assertRaises(ValueError):
                db.solution(root,"../path")

    @unittest.skipUnless(all(find_spec(pkg) for pkg in ("os_mech","os_render","os_photonics","shapely")),
                         "optional CAD and diffraction engines")
    def test_pruned(self):
        job = json.loads(subprocess.check_output([sys.executable,"benchmarks/relay_mask.py"]))
        job.update(history_limit=1,iterations=3,
                   detector=dict(near=1,far=0,origin_m=[.04,.0002,.0031],direction=[-1,0,0],
                                 axes=[[0,1,0],[0,0,1]],baseline_m=.024))
        with TemporaryDirectory() as root:
            cache = dict(root=root,revision="test",source_rows=1,block_rows=1,receiver_rows=1)

            def run(**kw):
                return thermal_relay.solve_cached(**dict(job,**kw),field_cache=cache)

            inline = run()
            cache["solution_rows"] = 32
            result = run()
            history = list(db.history(root,result["history_key"]))
            self.assertEqual([r["completed"] for r in history],[3,2,1])
            self.assertEqual(result["history"],inline["history"])
            self.assertEqual(history[0]["detector"],inline["detector"])
            for small,large in zip(result["sheets"],inline["sheets"],strict=True):
                self.assertEqual(small["absorbed_W"],large["absorbed_W"])
                self.assertLess(abs(small["thermal_mapping_error_W"]),1e-14)
                self.assertEqual(small["receiver_keys"],large["receiver_keys"])
                key = small["solution_key"]
                self.assertEqual(db.solution(root,key),json.loads(json.dumps(large["solution"])))
                temperatures = [x for chunk in db.blocks(root,key,"thermal","temperature_K") for x in chunk]
                self.assertEqual(temperatures,large["solution"]["thermal"]["temperature_K"])
            with patch("os_physics.instrument.heated_facets",side_effect=AssertionError), \
                 patch("os_physics.pupil_heat.coherent",side_effect=AssertionError):
                cp = json.loads(json.dumps(run(iterations=2)["checkpoint"]))
                self.assertEqual(result,run(iterations=1,checkpoint=cp))
            with self.assertRaisesRegex(ValueError,"changed"):
                run(detector=None,checkpoint=cp)
            old = history[-1]["sheets"][0]
            part = db.load(root,old["solution_key"])["thermal"]["temperature_K"]["$parts"][0]
            for name in (part+".archive",old["receiver_keys"][0]+".npy"):
                path = Path(root)/name
                saved = path.read_bytes()
                path.write_bytes(saved+b"x")
                with self.assertRaisesRegex(ValueError,"changed"):
                    run(checkpoint=cp)
                path.write_bytes(saved)
