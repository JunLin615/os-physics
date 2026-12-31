import json
import unittest

from os_physics import line_cycle, solid_loop
from test_shell_segments import channel


def command(a,b,dt=1,wet=(True,True),purge=False):
    return dict(duration_s=dt,wet=wet,purge=purge,head_Pa=[100000+a,100000+b],
                ambient_Pa=100000,ambient_K=300,feed_K=[305,290])


def case():
    segments = solid_loop.solve(**channel())["jacket_audit"]["base"]["segments"]
    return dict(segments=segments,wall_K=[310,320,290],wall_capacity_J_K=[8,3,5],
        h_W_m2K=[500]*3,heat_capacity_J_m3K=4e6,liquid_m3=[1e-6]*2,
        liquid_K=[300,301],resistance_Pa_s_m3=[1e9]*2,gas_Pa=100000,gas_K=300,
        gamma=1.4,commands=[command(1000,1000),command(2000,1000,purge=True),
            command(-1000,1000),command(0,-2000,3,wet=(False,True)),
            command(0,2000,3,wet=(False,True))])


class Cycle(unittest.TestCase):
    def test_cycle(self):
        run = line_cycle.solve(**case())
        json.dumps(run,allow_nan=False)
        self.assertAlmostEqual(run["capacity_m3"],4e-6,17)
        rows = run["steps"]
        self.assertEqual([x["mode"] for x in rows],
                         ["sealed","vented","full","full","vented","vented","vented","full"])
        a,b,c,d,e,f,g,h = rows
        # Independent isentropic work and equilibrium bound.
        self.assertAlmostEqual(a["gas_work_in_J"],.5*((2e-6/a["gas_m3"])**.4-1),12)
        self.assertAlmostEqual(a["gas_Pa"],101000,4)
        self.assertAlmostEqual(b["duration_s"],a["gas_m3"]/3e-6,13)
        self.assertAlmostEqual(c["port_in_m3"][0],c["duration_s"]*5e-7,16)
        self.assertAlmostEqual(d["port_in_m3"][0],-1e-6,16)
        self.assertAlmostEqual(e["duration_s"],2,12)
        self.assertAlmostEqual(e["gas_work_in_J"],-.4,12)
        self.assertAlmostEqual(f["liquid_m3"],0,16)
        self.assertAlmostEqual(g["duration_s"],2,12)
        self.assertAlmostEqual(h["port_in_m3"][1],1e-6,16)
        for row in rows:
            self.assertAlmostEqual(row["imbalance_J"],0,8)
            self.assertAlmostEqual(row["volume_error_m3"],0,16)
            self.assertAlmostEqual(row["mechanical_residual_J"],0,10)

    def test_partial(self):
        job = case()
        job.update(commands=[command(0,-2000,.75,(False,True))],liquid_m3=[4e-6,0])
        row, = line_cycle.solve(**job)["steps"]
        for s,c in zip(row["segments"],[0,4,6]):
            self.assertAlmostEqual(s["capacity_J_K"],c,11)
        self.assertAlmostEqual(row["imbalance_J"],0,9)
        job["segments"].reverse()
        with self.assertRaisesRegex(ValueError,"order"):
            line_cycle.solve(**job)

    def test_breakthrough(self):
        job = case()
        job.update(liquid_m3=[0,4e-6],commands=[command(-5000,5000)],h_W_m2K=[0]*3)
        run = line_cycle.solve(**job)
        self.assertAlmostEqual(run["steps"][0]["advected_J"],4e6*4e-6*(290-301),10)
        self.assertTrue(all(t==290 for v,t in run["columns_m3_K"][0]))
