import json
import unittest
from tempfile import TemporaryDirectory

from os_physics import parallel_cycle
from test_parallel_cycle import pair


def manifold():
    job = pair()
    tanks = job["lines"][0]["reservoirs"]
    for a in tanks:
        a.update(expose_m3=5e-6,immerse_m3=6e-6)
    for i,line in enumerate(job["lines"]):
        for key in ("reservoirs","gas_network","commands","gamma","gas_K","gas_Pa","liquid_m3","liquid_K"):
            del line[key]
        line.pop("log_resistance_per_K",None)
        line.update(station_K=[310-15*i]*3,resistance_Pa_s_m3=(i+1)*1e9)
    job.update(manifold=dict(reservoirs=tanks,gamma=1.4,header_Pa_s_m3=5e8,commands=[
        dict(duration_s=.2,pump_Pa=[1500,-1500]),
        dict(duration_s=.2,pump_Pa=[1000,0],conductance_fraction=[0,0]),
        dict(duration_s=.2,pump_Pa=[-1500,1500],conductance_fraction=[.25,1])]))
    return job


class Manifold(unittest.TestCase):
    def test_headers(self):
        job = manifold()
        rows = json.loads(json.dumps(parallel_cycle.solve(**job),allow_nan=False))["steps"]
        self.assertEqual(len(rows),4)
        for row in rows:
            a,b = row["branches"]
            self.assertAlmostEqual(row["thermal_error_J"],0.,8)
            self.assertAlmostEqual(row["mechanical_error_J"],0.,10)
            self.assertAlmostEqual(row["loss_error_J"],0.,12)
            for i in range(2):
                self.assertAlmostEqual(a["port_in_m3"][i]+b["port_in_m3"][i],row["port_in_m3"][i],18)
                self.assertAlmostEqual(row["reservoir_stored_J"][i]+row["port_in_J"][i],0.,9)
            if row["command"]==1:
                self.assertEqual(row["port_in_m3"],[0.,0.])
                self.assertEqual(row["resistance_J"],0.)
            else:
                ratio = 2 if row["command"]==0 else .5
                self.assertAlmostEqual(a["port_in_m3"][0]/b["port_in_m3"][0],ratio)
                self.assertAlmostEqual(a["resistance_J"]/b["resistance_J"],ratio)
        self.assertGreater(rows[0]["port_in_m3"][0],0.)
        self.assertLess(rows[-1]["port_in_m3"][0],0.)
        with TemporaryDirectory() as d:
            args = dict(source="synthetic",revision="test")
            first = parallel_cycle.stream(d+"/r",job,**args,budget=2)
            tail = parallel_cycle.stream(d+"/r",job,**args,resume=True)
            self.assertEqual(first["steps"]+tail["steps"],rows)

    def test_expose(self):
        job = manifold()
        job["manifold"]["reservoirs"][0].update(expose_m3=9.95e-6,immerse_m3=9.99e-6)
        run = parallel_cycle.solve(**job)
        self.assertTrue(run["pickup_exposed"])
        self.assertFalse(run["complete"])
        self.assertAlmostEqual(run["steps"][0]["port_in_m3"][0],5e-8,17)

    def test_inverted_return(self):
        job = manifold()
        a = job["manifold"]["reservoirs"][1]
        a.update(lower_m3=4e-6,lower_K=300,upper_K=300,temperature_K=300,
                 convective_adjustment=True)
        for b in job["lines"]:
            b.update(station_K=[290.]*3,h_W_m2K=[0.]*3)
        row = parallel_cycle.solve(**job)["steps"][0]
        tank = row["reservoirs"][1]
        self.assertEqual(tank["lower_K"],tank["upper_K"])
        dv = row["port_in_m3"][0]
        mean = (300*1e-5+290*dv)/(1e-5+dv)
        self.assertAlmostEqual(tank["temperature_K"],mean,9)
        self.assertAlmostEqual(tank["overturn_J"],4e6*4e-6*(300-mean),8)
