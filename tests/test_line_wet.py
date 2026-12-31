import json
import math
import unittest
from tempfile import TemporaryDirectory

from os_physics import line_cycle
from test_line_cycle import case, command, finite
from test_line_gas import cycle


class Wet(unittest.TestCase):
    def test_drain(self):
        # One station, fully draining over 1 s. Mean residence time 0.5 s.
        job = case()
        s = job["segments"][0]
        job.update(segments=[s],wall_K=[320],wall_capacity_J_K=[4],
                   h_W_m2K=[6/s["wall_m2"]],liquid_m3=[s["volume_m3"],0],
                   liquid_K=[300,300],commands=[command(0,-1500,1,(False,True))])
        row = line_cycle.solve(**job,continuous_wet=True)["steps"][0]
        wall, = row["segments"]
        # Liquid gain is 6*(Tw-300)*integral_0^1(1-exp(-t))dt.
        tw = (4*320+6*300/math.e)/(4+6/math.e)
        self.assertAlmostEqual(wall["wall_K"],tw,11)
        self.assertAlmostEqual(wall["wet_m2_s"],s["wall_m2"]/2,15)
        self.assertAlmostEqual(row["port_in_J"][1],-1800-4*(320-tw),9)

    def test_reversing(self):
        for job in [case(),finite(),cycle()]:
            rows = line_cycle.solve(**job,continuous_wet=True)["steps"]
            for s in rows:
                self.assertAlmostEqual(s["volume_error_m3"],0,16)
                self.assertAlmostEqual(s["imbalance_J"],0,8)
                if "reservoirs" in s:
                    self.assertTrue(all(290<=a["temperature_K"]<=320 for a in s["reservoirs"]))
                if s["mode"]=="full":
                    for d,e in zip(s["port_in_m3"],s["port_in_J"]):
                        if d:
                            self.assertTrue(289<e/d/4e6<321)
                    for a,b in zip(s["segments"],job["segments"]):
                        self.assertAlmostEqual(a["wet_m2_s"],b["wall_m2"]*s["duration_s"],6)

    def test_resume(self):
        args = dict(source="synthetic",revision="test",frame="bench")
        for job in [cycle(),case()]:
            job.update(continuous_wet=True)
            full = line_cycle.solve(**job)
            with TemporaryDirectory() as d:
                before = line_cycle.stream(d+"/line",job,budget=1,**args)
                self.assertFalse(before["complete"])
                after = line_cycle.stream(d+"/line",job,resume=True,**args)
                self.assertTrue(after["complete"])
                self.assertEqual(before["steps"]+after["steps"],full["steps"])
                self.assertEqual(json.loads(json.dumps(after["columns_m3_K"])),
                                 json.loads(json.dumps(full["columns_m3_K"])))
                job["wall_K"][0] += 1
                with self.assertRaisesRegex(ValueError,"changed"):
                    line_cycle.stream(d+"/line",job,resume=True,**args)
