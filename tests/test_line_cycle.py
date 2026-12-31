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


def finite():
    job = case()
    tanks = [dict(liquid_m3=v,capacity_m3=50e-6,expose_m3=9e-6,immerse_m3=10e-6,
                  temperature_K=t,wet=True) for v,t in [(10e-6,308),(12e-6,290)]]
    commands = [command(1000,-1000,2),command(-2000,2000,2)]
    for c in commands:
        del c["feed_K"],c["wet"]
    return dict(job,reservoirs=tanks,liquid_m3=[4e-6,0],commands=commands)


class Levels(unittest.TestCase):
    def test_spill(self):
        run = line_cycle.solve(**finite())
        a,b,c,d,e = run["steps"]
        # 1 mL/s until uncovering, 1 mL drain. Then 2 mL/s refill,
        # 1 mL/s spill until the receiving pickup submerges.
        self.assertEqual([x["wet"][0] for x in run["steps"]],[True,False,False,False,True])
        self.assertEqual([x["mode"] for x in run["steps"]],["full","vented","vented","full","full"])
        for row,t in zip(run["steps"],[1,2,2.5,3.5,4]):
            self.assertAlmostEqual(row["time_s"],t,12)
            self.assertAlmostEqual(row["exchange_error_J"],0,8)
            self.assertAlmostEqual(sum(a["liquid_m3"] for a in row["reservoirs"])+row["liquid_m3"],
                                   26e-6,16)
        self.assertGreater(b["reservoirs"][1]["temperature_K"],290)
        self.assertAlmostEqual(c["port_in_J"][1],4*b["reservoirs"][1]["temperature_K"],8)

    def test_sealed_trip(self):
        job = finite()
        job["reservoirs"][0]["liquid_m3"] = 9.003e-6
        job.update(liquid_m3=[1e-6]*2,commands=job["commands"][:1])
        job["commands"][0]["head_Pa"] = [101000]*2
        a,b,c = line_cycle.solve(**job)["steps"]
        self.assertEqual(a["mode"],"sealed")
        self.assertAlmostEqual(a["gas_Pa"],1e5*(2/1.994)**1.4,6)
        self.assertFalse(a["reservoirs"][0]["wet"])
        self.assertEqual(b["mode"],"vented")
        self.assertEqual(c["mode"],"full")

    def test_reversal_and_overflow(self):
        job = case()
        job["commands"] = [command(2000,1000,.25)]
        a,b = line_cycle.solve(**job)["steps"]
        self.assertAlmostEqual(a["gas_Pa"],101000,6)
        self.assertGreater(a["port_in_m3"][1],0)
        self.assertLess(b["port_in_m3"][1],0)
        job = finite()
        job["reservoirs"][1]["capacity_m3"] = 12.5e-6
        with self.assertRaisesRegex(ValueError,"overflow"):
            line_cycle.solve(**job)

    def test_right_plug_order(self):
        job = case()
        # From the right feed 0.25 mL at 290 K, then 0.25 mL at 280 K.
        # Drain 0.25 mL at that same end. The last parcel must exit first.
        first = command(0,1000,.25,(False,True))
        second = dict(first,feed_K=[305,280])
        third = command(0,-1000,.25,(False,True))
        job.update(liquid_m3=[0,1.25e-6],commands=[first,second,third],h_W_m2K=[0]*3)
        a,b,c = line_cycle.solve(**job)["steps"]
        self.assertAlmostEqual(c["advected_J"],-280,11)
        self.assertAlmostEqual(b["segments"][2]["liquid_K"],(280+290+4*301)/6,10)


def backed():
    job = finite()
    for a in job["reservoirs"]:
        a.update(gas_Pa=100000,gas_K=300,area_m2=.0001,hydro_Pa_m=10000,
                 base_m=-.1,liquid_m3=10e-6)
    for c in job["commands"]:
        c.update(head_Pa=[None,None],pump_Pa=[1000,-1000])
    job["commands"][1]["pump_Pa"] = [-1000,1000]
    return job


class GasBacked(unittest.TestCase):
    def test_bidirectional(self):
        job = backed()
        for cmd in job["commands"]:
            cmd["duration_s"] = 6
        a,b = line_cycle.solve(**job)["steps"]
        for s,sign in zip([a,b],[1,-1]):
            x,y = s["reservoirs"]
            self.assertAlmostEqual(x["liquid_m3"]+y["liquid_m3"],20e-6,16)
            for tank in [x,y]:
                air = 50e-6-tank["liquid_m3"]
                self.assertAlmostEqual(tank["gas_Pa"]*air/tank["gas_K"],4/300,13)
            self.assertGreater(s["port_in_m3"][0]*sign,0)
            self.assertAlmostEqual(s["mechanical_residual_J"],0,11)
            # Independent end-pressure balance after a long hold.
            self.assertAlmostEqual(x["gas_Pa"]-y["gas_Pa"]+
                (x["liquid_m3"]-y["liquid_m3"])*1e8+sign*2000,0,2)
        for tank,part in zip(a["reservoirs"],a["pressure_budget"]):
            self.assertAlmostEqual(part["gas_work_in_J"],
                (tank["gas_Pa"]*(50e-6-tank["liquid_m3"])-4)/.4,11)

    def test_finite_duration(self):
        from scipy.integrate import quad
        job = backed()
        row = line_cycle.solve(**job)["steps"][0]
        def delta(d):
            return 2000-2e8*d+1e5*((40e-6/(40e-6+d))**1.4-(40e-6/(40e-6-d))**1.4)
        end = row["port_in_m3"][0]
        self.assertAlmostEqual(quad(lambda d:2e9/delta(d),0,end)[0],2,7)
        self.assertAlmostEqual(delta(end),1.49154398,6)

    def test_three_gases(self):
        job = backed()
        job.update(liquid_m3=[1e-6]*2,commands=job["commands"][:1])
        job["commands"][0].update(pump_Pa=[5000]*2)
        row, = line_cycle.solve(**job)["steps"]
        d = row["port_in_m3"][0]
        self.assertAlmostEqual(1e5*(40e-6/(40e-6+d))**1.4+5000-1e8*d,
                               1e5*(1e-6/(1e-6-d))**1.4,5)
        self.assertAlmostEqual(row["mechanical_residual_J"],0,11)

    def test_purge(self):
        job = backed()
        job.update(liquid_m3=[1.75e-6]*2,commands=job["commands"][:1])
        job["commands"][0].update(pump_Pa=[5000]*2,purge=True)
        a,b = line_cycle.solve(**job)["steps"]
        self.assertEqual([a["mode"],b["mode"]],["vented","full"])
        self.assertAlmostEqual(a["gas_work_in_J"],.05,12)
        self.assertAlmostEqual(a["mechanical_residual_J"],0,11)

    def test_mixed_trip(self):
        job = backed()
        job["reservoirs"][0] = finite()["reservoirs"][0]
        job["commands"] = job["commands"][:1]
        job["commands"][0].update(head_Pa=[101000,None],pump_Pa=[0,-6000],duration_s=.8)
        a,b = line_cycle.solve(**job)["steps"]
        self.assertAlmostEqual(a["port_in_m3"][0],1e-6,16)
        self.assertEqual(b["mode"],"vented")
        self.assertGreater(b["gas_m3"],0)
        self.assertAlmostEqual(b["mechanical_residual_J"],0,11)
