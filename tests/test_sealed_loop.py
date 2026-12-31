import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from os_physics import lens_cooling, solid_loop


class SealedLoop(unittest.TestCase):
    def setUp(self):
        self.job = json.loads((Path(__file__).parents[1]/"studies/sealed_loop.json").read_text())

    def test_branch_and_energy(self):
        result = lens_cooling.thermal_loop(**self.job)
        old = 0.
        for i, pressure in enumerate([120000, 90000]):
            row = result["steps"][i]
            tank = row["cooling"]["sealed"]
            q = sum(tank["flow_m3_s"])
            self.assertGreater(q*(1 if not i else -1), 0.)
            self.assertAlmostEqual(pressure-tank["bottom_Pa"], q*1e8+1.5e7*(q-old))
            old = q
            self.assertAlmostEqual(tank["gas_K"]/3, tank["gas_Pa"]*tank["headspace_m3"])
            # Independent open-system first law, with advective flux only at source.
            feed = 302 if q > 0 else result["history_K"][i+1][1]
            supplied = 10+feed*4e6*q+tank["gas_work_in_J"]+tank["external_J"]
            stored = row["thermal"]["intervals"][0]["stored_J"] + sum(
                tank[key+"_stored_J"] for key in ("gas","liquid","wall"))
            self.assertAlmostEqual(supplied, stored, places=7)

    def test_solid_and_compression(self):
        job = solid_loop.example()
        job["cooling"]["ports"] = dict(inlet=dict(pressure_Pa=[120000,90000],temperature_K=300))
        job["cooling"]["sealed"] = dict(self.job["cooling"]["sealed"],port="outlet",
                                      gas_liquid_W_K=0,gas_wall_W_K=0)
        result = solid_loop.solve(**job)
        for row in result["steps"]:
            tank = row["cooling"]["sealed"]
            self.assertAlmostEqual(tank["gas_Pa"], 1e5*(.001/tank["headspace_m3"])**1.4)

    def test_closed_mixing(self):
        # 5 mL per second pumped in a closed two-branch ring.
        # Two 40 J/K cells, 4000 J/K tank. No volume change or work.
        circuit = self.job["cooling"]
        circuit["branches"] = circuit["branches"][1:]
        circuit["ports"] = {}
        circuit["branches"][0]["pump"] = dict(head_Pa=1100,curve_Pa_s2_m6=0)
        circuit["sealed"].update(gas_liquid_W_K=0, liquid_wall_W_K=0)
        self.job["network"].update(links=[],initial_K=[300,300,310,300])
        result = lens_cooling.thermal_loop(**self.job)
        tank = result["steps"][0]["cooling"]["sealed"]
        self.assertAlmostEqual(tank["level_m"],.1)
        matrix = [[60,-20,0],[0,60,-20],[-20,0,4020]]
        expected = np.linalg.solve(matrix,[40*310,40*300,4000*300])
        np.testing.assert_allclose(result["history_K"][1][2:]+[tank["liquid_K"]],
                                   expected,rtol=0,atol=1e-9)

    def test_restart(self):
        with TemporaryDirectory() as root:
            args = dict(revision="test",source="synthetic",frame="bench")
            lens_cooling.stream_loop(root+"/job",self.job,budget=1,**args)
            end = lens_cooling.stream_loop(root+"/job",self.job,resume=True,**args)
            self.assertEqual(end["temperature_K"],lens_cooling.thermal_loop(**self.job)["temperature_K"])

    def test_float_valves(self):
        case = json.loads((Path(__file__).parents[1]/"studies/level_network.json").read_text())
        r = lens_cooling.thermal_loop(**case)
        json.dumps(r, allow_nan=False)
        rows = [p for step in r["steps"] for p in step["cooling"]["valve_steps"]]
        self.assertEqual(len(rows), 4)
        level = .1
        old = [0., 0.]
        for i, p in enumerate(rows):
            dt = p["end_s"]-p["start_s"]
            tank = p["cooling"]["sealed"]
            q = tank["flow_m3_s"]
            level += dt*sum(q)/.01
            self.assertAlmostEqual(level, tank["level_m"])
            if i in (0, 3):
                self.assertEqual(q[0], 0.)
            else:
                # Static pressure differs by rho g z, piezometric head is identical.
                self.assertAlmostEqual(1020., tank["static_Pa"]["bottom"]-tank["static_Pa"]["high"])
                self.assertAlmostEqual(0., 1e8*(q[0]-q[1])+1e7*(q[0]-q[1]-old[0]+old[1])/dt)
            if i in (0, 2):
                self.assertAlmostEqual(level, .103 if not i else .102)
            self.assertGreater(sum(q)*(1 if i < 2 else -1), 0.)
            old = q
            feed = 302 if sum(q) > 0 else p["thermal"]["temperature_K"][1]
            storage = p["thermal"]["intervals"][0]["stored_J"] + sum(
                tank[key+"_stored_J"] for key in ("gas","liquid","wall"))
            self.assertAlmostEqual(storage, dt*(10+feed*4e6*sum(q))
                                   +tank["gas_work_in_J"]+tank["external_J"], places=7)
        self.assertAlmostEqual(r["totals"]["input_J"], 20.)
        with TemporaryDirectory() as root:
            args = dict(revision="test",source="synthetic",frame="bench")
            lens_cooling.stream_loop(root+"/job",case,budget=1,**args)
            end = lens_cooling.stream_loop(root+"/job",case,resume=True,**args)
            self.assertEqual(end["temperature_K"],r["temperature_K"])
            self.assertEqual(end["totals"],r["totals"])
