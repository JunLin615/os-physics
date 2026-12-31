import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from os_physics import lens_cooling


class Chambers(unittest.TestCase):
    def setUp(self):
        self.job = json.loads((Path(__file__).parents[1]/"studies/chamber_loop.json").read_text())
        self.tanks = self.job["cooling"]["sealed"]["tanks"]

    def test_reversal(self):
        r = lens_cooling.thermal_loop(**self.job)
        json.dumps(r, allow_nan=False)
        pv = 100
        level = .1
        for i,step in enumerate(r["steps"]):
            row = step["cooling"]["sealed"]
            a,b = row["tanks"].values()
            (q,),(dry,) = step["cooling"]["network"]["flow_m3_s"]
            self.assertEqual(dry,0)
            self.assertGreater(q*(1 if i==0 else -1),0)
            level -= q/.01
            self.assertAlmostEqual(level,a["level_m"])
            self.assertAlmostEqual(.2-level,b["level_m"])
            self.assertAlmostEqual(q*1e8,a["gas_Pa"]-b["gas_Pa"]+
                                   1e4*(2*level-.25)+(0 if i else 10000))
            pv += .0001*(b["gas_Pa"]-a["gas_Pa"])
            self.assertAlmostEqual(pv,a["gas_Pa"]*(.2-level)*.01)
            self.assertAlmostEqual(200-pv,b["gas_PV_J"])
            self.assertAlmostEqual(q/(-2),a["upward_m3_s"][0])
            self.assertAlmostEqual(step["thermal"]["intervals"][0]["stored_J"]
                                   +a["stored_J"]+b["stored_J"],10)
        with TemporaryDirectory() as d:
            args = dict(revision="test",source="synthetic",frame="bench")
            lens_cooling.stream_loop(d+"/state",self.job,budget=1,**args)
            end = lens_cooling.stream_loop(d+"/state",self.job,resume=True,**args)
            self.assertEqual(end["temperature_K"],r["temperature_K"])

    def test_no_siphon(self):
        self.tanks["warm"]["base_m"] = 0
        self.job["cooling"]["branches"][0].pop("pump")
        for row in lens_cooling.thermal_loop(**self.job)["steps"]:
            self.assertEqual(row["cooling"]["network"]["flow_m3_s"], [[0.],[0.]])

    def test_dry(self):
        self.tanks["cold"]["ports_m"]["low"] = .098
        r = lens_cooling.thermal_loop(**self.job)
        self.assertEqual(r["steps"][1]["cooling"]["sealed"]["isolated_branches"],[0,1])
        self.tanks["cold"]["ports_m"]["high"] = .01
        with self.assertRaisesRegex(ValueError,"unique"):
            lens_cooling.thermal_loop(**self.job)

    def test_wet_and_dry_again(self):
        s = self.job["cooling"]["sealed"]
        s.update(reopen_m=.0005,event_scans=2)
        self.tanks["warm"]["ports_m"]["air"] = .102
        self.tanks["cold"]["ports_m"].update(vent=.02,v2=.15)
        s["gas_links"][0]["a"] = "v2"
        whole = lens_cooling.thermal_loop(**self.job)
        pieces = [p for step in whole["steps"] for p in step["cooling"]["valve_steps"]]
        self.assertEqual([p["cooling"]["sealed"]["changed_ports"] for p in pieces],
                         [["air"],[],["air"],[]])
        for i,p in enumerate(pieces):
            a = p["cooling"]["sealed"]
            dt = p["end_s"]-p["start_s"]
            if i in (0,2):
                self.assertAlmostEqual(a["tanks"]["warm"]["level_m"],.1025 if i==0 else .102)
            self.assertEqual(a["gas_transfer_PV_J"][0]==0,i in (1,2))
            self.assertEqual(a["isolated_branches"],[1] if i in (0,3) else [])
            self.assertAlmostEqual(p["thermal"]["intervals"][0]["stored_J"]+
                                   sum(t["stored_J"] for t in a["tanks"].values()),10*dt)
        # First opening from PV conservation at a prescribed 25 mL transfer.
        # S = gas pressure difference. Resistance gives S = 9450 - 2500/t.
        # Two gas volumes satisfy S = 100/(.000975) - 100/(.001025)
        # minus S*t*conductance*(1/.000975+1/.001025).
        dt = pieces[0]["end_s"]
        difference = 9450-2500/dt
        self.assertAlmostEqual(difference, (100-.0001*difference*dt)/.000975
                              -(100+.0001*difference*dt)/.001025,places=6)
        with TemporaryDirectory() as d:
            args = dict(revision="test",source="synthetic",frame="bench")
            lens_cooling.stream_loop(d+"/state",self.job,budget=1,**args)
            end = lens_cooling.stream_loop(d+"/state",self.job,resume=True,**args)
            self.assertEqual(end["temperature_K"],whole["temperature_K"])
            self.assertEqual(end["totals"],whole["totals"])

    def test_gas_fixed_volumes(self):
        # Stop both liquid branches. At fixed equal volume V the pressure
        # difference falls by a factor 1/(1+2 gamma k dt/V) per BE step.
        s = self.job["cooling"]["sealed"]
        s.update(gamma=1.4)
        self.tanks["cold"]["ports_m"]["low"] = .15
        self.tanks["warm"].update(gas_K=337,gas_Pa=116000.)
        inv = 100/300
        for i,row in enumerate(lens_cooling.thermal_loop(**self.job)["steps"],1):
            r = row["cooling"]["sealed"]
            a,b = r["tanks"].values()
            delta = 16000/1.28**i
            self.assertAlmostEqual(a["gas_Pa"],108000-delta/2)
            self.assertAlmostEqual(b["gas_Pa"],108000+delta/2)
            self.assertAlmostEqual(r["gas_transfer_enthalpy_J"][0],-.00035*delta)
            inv += .0001*delta/b["gas_K"]
            self.assertAlmostEqual(a["gas_nR_J_K"],inv)
            self.assertAlmostEqual(b["gas_nR_J_K"],100/300+116/337-inv)

    def test_gas_isentropic(self):
        s = self.job["cooling"]["sealed"]
        s.update(gamma=1.4,gas_links=[])
        for row in lens_cooling.thermal_loop(**self.job)["steps"]:
            for t in row["cooling"]["sealed"]["tanks"].values():
                ratio = .1/(.2-t["level_m"])
                self.assertAlmostEqual(t["gas_Pa"],1.e5*ratio**1.4)
                self.assertAlmostEqual(t["gas_K"],300*ratio**.4)
                self.assertAlmostEqual(t["gas_work_in_J"],t["gas_stored_J"])

    def test_gas_heat_and_restart(self):
        s = self.job["cooling"]["sealed"]
        s.update(gamma=1.4)
        self.tanks["warm"].update(gas_K=320,gas_liquid_W_K=.1,gas_bath_K=295,gas_bath_W_K=.5)
        whole = lens_cooling.thermal_loop(**self.job)
        json.dumps(whole,allow_nan=False)
        for step in whole["steps"]:
            a,b = step["cooling"]["sealed"]["tanks"].values()
            self.assertAlmostEqual(a["gas_nR_J_K"]+b["gas_nR_J_K"],100/300+100/320)
            self.assertAlmostEqual(b["gas_to_liquid_J"],.1*(b["gas_K"]-b["layers_K"][-1]))
            self.assertAlmostEqual(b["gas_bath_in_J"],.5*(295-b["gas_K"]))
            self.assertAlmostEqual(step["thermal"]["intervals"][0]["stored_J"] +
                sum(t["stored_J"]+t["gas_stored_J"]-t["gas_work_in_J"] for t in (a,b)),
                10+b["gas_bath_in_J"])
        with TemporaryDirectory() as d:
            args = dict(revision="test",source="synthetic",frame="bench")
            lens_cooling.stream_loop(d+"/state",self.job,budget=1,**args)
            end = lens_cooling.stream_loop(d+"/state",self.job,resume=True,**args)
            self.assertEqual(end["temperature_K"],whole["temperature_K"])
            self.assertEqual(end["totals"],whole["totals"])
        del s["gamma"]
        with self.assertRaises(ValueError):
            lens_cooling.thermal_loop(**self.job)

    def test_empty_line_and_reprime(self):
        self.job["network"]["times_s"] = [0,1,2,3]
        self.job["cooling"]["branches"][0]["pump"]["head_Pa"] = [10000,0,10000]
        s = self.job["cooling"]["sealed"]
        s.update(gamma=1.4,reopen_m=.0005,priming_lines=[dict(pickup="tap",receiver="cold",
            capacity_m3=5e-7,fill_m3_s=2e-6,drain_m3_s=1e-6)])
        self.tanks["warm"]["ports_m"]["tap"] = .1015
        whole = lens_cooling.thermal_loop(**self.job)
        pieces = [p for row in whole["steps"] for p in row["cooling"]["valve_steps"]]
        v = 0.
        for p in pieces:
            dt = p["end_s"]-p["start_s"]
            r = p["cooling"]["sealed"]
            line, = r["priming_lines"]
            a,b = r["tanks"].values()
            vol = .01*(.2-a["level_m"])+5e-7-line["liquid_m3"]
            self.assertAlmostEqual(a["gas_Pa"]*vol/a["gas_K"]+b["gas_PV_J"]/b["gas_K"],
                                   200.05/300,places=11)
            self.assertAlmostEqual(.01*(a["level_m"]+b["level_m"])+line["liquid_m3"],.002,places=14)
            self.assertAlmostEqual(line["imbalance_J"],0.)
            self.assertAlmostEqual(line["gas_draw_m3"],v-line["liquid_m3"],places=15)
            v = min(5e-7,v+dt*2e-6) if r["wet"]["tap"] else max(0.,v-dt*1e-6)
            self.assertAlmostEqual(v,line["liquid_m3"],places=14)
            self.assertAlmostEqual(p["thermal"]["intervals"][0]["stored_J"]+line["stored_J"]+
                sum(t["stored_J"]+t["gas_stored_J"]-t["gas_work_in_J"] for t in (a,b)),10*dt)
        self.assertEqual([p["cooling"]["sealed"]["priming_lines"][0]["temperature_K"] is None
                          for p in pieces],[True,False,False,False,True,False])
        with TemporaryDirectory() as d:
            args = dict(revision="test",source="synthetic",frame="bench")
            lens_cooling.stream_loop(d+"/state",self.job,budget=2,**args)
            end = lens_cooling.stream_loop(d+"/state",self.job,resume=True,**args)
            self.assertEqual(end["totals"],whole["totals"])
            self.assertEqual(end["temperature_K"],whole["temperature_K"])
