import json
import unittest
from tempfile import TemporaryDirectory

from os_physics import line_cycle,solid_loop
from test_line_gas import cycle
from test_shell_segments import channel


def specimen():
    line = cycle()
    del line["segments"]
    assembly = channel()
    for key in ["subtract_jackets","network","cooling"]:
        del assembly[key]
    assembly["bodies"]["plate"] = dict(initial_K=[305]*4,grid=dict(
        shape=[2,2,1],spacing_m=[.025,.025,.01],origin_m=[0,0,.03],
        capacity_J_m3K=2e6,k_W_mK=5))
    assembly["interfaces"] = [dict(face_a=["plate","z-"],face_b=["base","z+"],
                                   resistance_m2K_W=.001)]
    assembly["heaters"] = [dict(face=["plate","z+"],power_W=[5,0])]
    return solid_loop.lined_cycle(line,**assembly)


class Lined(unittest.TestCase):
    def test_combined(self):
        job = json.loads(json.dumps(specimen()))
        rows = line_cycle.solve(**job)["steps"]
        previous = job["wall_K"]
        total = 0.
        for r in rows:
            s = r["solid"]
            self.assertEqual(len(s["temperature_K"]),76)
            total += s["input_J"]
            self.assertAlmostEqual(s["imbalance_J"],0,9)
            for a,b,c,q in zip(previous,r["segments"],job["wall_capacity_J_K"],s["to_liner_J"]):
                self.assertAlmostEqual(c*(b["wall_K"]-a)+b["wall_to_liquid_J"],q,9)
            previous = [b["wall_K"] for b in r["segments"]]
        # 71 cm³ at 1 W/cm³, plus 5 W surface heating for half a second.
        self.assertAlmostEqual(total,180,9)
        self.assertLess(rows[-1]["solid"]["temperature_K"][-1],305)
        with TemporaryDirectory() as d:
            args = dict(source="synthetic",revision="test",frame=job["solid"]["frame"])
            left = line_cycle.stream(d+"/run",job,budget=2,**args)
            right = line_cycle.stream(d+"/run",job,resume=True,**args)
            self.assertEqual(left["steps"]+right["steps"],rows)
