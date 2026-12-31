import json
from copy import deepcopy
from math import exp
from tempfile import TemporaryDirectory
import unittest

from os_physics import parallel_cycle, line_cycle
from test_shell_segments import channel
from test_line_gas import cycle
from test_lined_cycle import specimen


def pair():
    job = channel()
    for key in ["subtract_jackets","network","cooling"]:
        del job[key]
    job["bodies"]["other"] = deepcopy(job["bodies"]["base"])
    job["bodies"]["other"]["grid"].update(origin_m=[0,0,.03],generation_W_m3=0)
    job["shell_segments"]["other"] = [dict(node=s["node"]+3,cells=s["cells"])
                                     for s in job["shell_segments"]["base"]]
    job["jackets"] += [dict(p,body="other",vertices_m=[[x,y,z+.03] for x,y,z in p["vertices_m"]])
                       for p in job["jackets"]]
    job["interfaces"] = [dict(face_a=["other","z-"],face_b=["base","z+"],resistance_m2K_W=.001)]
    a,b = cycle(),cycle()
    for line in [a,b]:
        del line["segments"]
        line["commands"][1]["duration_s"] = .1
    b["commands"][0]["duration_s"] = .45
    b["commands"][1]["duration_s"] = .15
    b.update(axial_W_K=[.1,.2],log_resistance_per_K=-.02,reference_K=299)
    b["reservoirs"][0].update(lower_m3=5e-6,lower_K=290,upper_K=310,temperature_K=300,mix_W_K=.2)
    return parallel_cycle.compile_case([a,b],times_s=[0,.3,.6],**job)


class Parallel(unittest.TestCase):
    def test_clocks(self):
        job = json.loads(json.dumps(pair()))
        rows = json.loads(json.dumps(parallel_cycle.solve(**job),allow_nan=False))["steps"]
        self.assertAlmostEqual(sum(s["solid"]["input_J"] for s in rows),71*.6,10)
        self.assertEqual(len(rows[-1]["solid"]["temperature_K"]),144)
        for r in rows:
            self.assertAlmostEqual(r["thermal_error_J"],0,8)
            self.assertAlmostEqual(r["mechanical_error_J"],0,10)
            for branch in r["branches"]:
                self.assertEqual(branch["time_s"],r["time_s"])
                self.assertAlmostEqual(branch["exchange_error_J"],0,8)
        for t in [.3,.45,.5,.6]:
            self.assertTrue(any(abs(r["time_s"]-t)<1e-14 for r in rows))
        a,b = rows[0]["branches"]
        self.assertEqual(b["gas_network"]["event"],"trip")
        self.assertIsNone(a["gas_network"]["event"])
        self.assertAlmostEqual(b["resistance_Pa_s_m3"][0]/1e9,exp(-.02),10)
        d = b["port_in_m3"][0]
        self.assertAlmostEqual(b["port_in_J"][0],4e6*(310*d-20*5e-6*(1-exp(-d/5e-6))),10)
        with TemporaryDirectory() as tmp:
            args = dict(source="synthetic",revision="test")
            x = parallel_cycle.stream(tmp+"/r",job,**args,budget=2)
            y = parallel_cycle.stream(tmp+"/r",job,**args,resume=True)
            self.assertFalse(x["complete"])
            self.assertTrue(y["complete"])
            self.assertEqual(x["steps"]+y["steps"],rows)

    def test_solid_transfer(self):
        job = pair()
        for a in job["lines"]:
            a["commands"] = [dict(a["commands"][0],duration_s=.03,pump_Pa=[0.,0.])]
            a["wall_K"] = [300.]*3
            a["liquid_K"] = [300.]*2
        job.update(times_s=[0,.03],max_step_s=.01)
        graph = job["solid"]
        graph["power_W"] = graph["power_W"][:1]
        coupled = parallel_cycle.solve(**job)["steps"]
        # Cut only the solid-solid joint, leaving both jackets attached.
        joint = [(i,j,g) for i,j,g in graph["links"] if min(i,j)<72<=max(i,j)<144]
        graph["links"] = [[i,j,g] for i,j,g in graph["links"] if not min(i,j)<72<=max(i,j)<144]
        isolated = parallel_cycle.solve(**job)["steps"]
        self.assertEqual(len(coupled),3)
        received = 0.
        for row in coupled:
            t = row["solid"]["temperature_K"]
            received += row["duration_s"]*sum(g*(t[min(i,j)]-t[max(i,j)]) for i,j,g in joint)
        self.assertGreater(received,0.)
        stored = sum(c*(x-300.) for c,x in zip(graph["capacity_J_K"][72:],t[72:]))
        exported = sum(sum(row["solid"]["to_liner_J"][3:]) for row in coupled)
        self.assertAlmostEqual(stored+exported,received,9)
        self.assertAlmostEqual(max(isolated[-1]["solid"]["temperature_K"][72:]),300.,10)

    def test_single(self):
        job = specimen()
        ref = line_cycle.solve(**job)["steps"]
        graph = job.pop("solid")
        rows = parallel_cycle.solve(lines=[job],solid=graph,times_s=[0,.5,2.5])["steps"]
        self.assertEqual(len(ref),len(rows))
        for a,b in zip(ref,rows):
            self.assertAlmostEqual(a["time_s"],b["time_s"],12)
            for x,y in zip(a["solid"]["temperature_K"],b["solid"]["temperature_K"]):
                self.assertAlmostEqual(x,y,10)
