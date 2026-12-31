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
