import json
from pathlib import Path
import unittest

from benchmarks.fin_304 import case
from os_physics import solve


class Channels(unittest.TestCase):
    def setUp(self):
        self.a = json.loads((Path(__file__).parents[1]/"examples/fin_channels.json").read_text())
        self.p = self.a["loaded_cover"]
        self.p.update(delay_s=[.12]*2,rate_ppm=[20]*2,gain_ratio=[1.02]*2)

    def cells(self):
        return solve(self.a)["loaded_cover"]["cells"]

    def test_generating_point(self):
        self.assertEqual(self.cells()[0]["midpoint"],"witness")
        self.p.update(rate_ppm=[0,0])
        self.assertEqual(self.cells(),[])

    def test_gain_width(self):
        self.p.update(gain_ratio=[.98,1.03],resolution_gain=.01)
        cells = self.cells()
        self.assertTrue(any(a<=1.02<=b for a,b in (c["gain_ratio"] for c in cells)))
        self.assertTrue(all(c["gain_ratio"][0]>1.01 for c in cells))

    def test_loaded_material(self):
        alt = case(3.74382,502)
        self.p["rod"].update({k:alt[k] for k in ("axial_W_m_K","capacity_J_m_K")})
        self.p.update(gain_ratio=[.5,3],resolution_gain=3)
        self.assertEqual(self.cells(),[])

    def test_uncertainty(self):
        self.p["rod"]["probe_ranges"] = [dict(lead_W_K=[.00099,.00101]),{}]
        self.assertTrue(self.cells())
        self.p["rod"]["probe_ranges"] = [dict(lead_W_K=[1e-10,1.]),{}]
        self.assertEqual(self.cells()[0]["midpoint"],"unresolved")

    def test_invalid(self):
        for change in (dict(channels=[0,0]),dict(channels=[0,2]),dict(gain_ratio=[0.,1.])):
            with self.assertRaises(ValueError):
                solve(dict(self.a,loaded_cover=dict(self.p,**change)))
