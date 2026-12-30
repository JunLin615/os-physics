import copy
import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class MaterialCells(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/fin_channels.json").read_text())
        self.cover = self.case["loaded_cover"]
        self.cover.update(delay_s=[.12]*2,rate_ppm=[20]*2,gain_ratio=[1.02]*2,
                          material_resolution=.01)
        self.rod = self.cover["rod"]
        self.capacity = self.rod["capacity_J_m_K"]
        self.bounds = [.9*self.capacity,1.1*self.capacity]
        self.rod["rod_ranges"] = dict(capacity_J_m_K=self.bounds)

    def cells(self):
        return solve(self.case)["loaded_cover"]["cells"]

    def test_shared_rod_and_segmented_lead(self):
        first = self.rod["probes"][0]
        del first["lead_W_K"],first["lead_capacity_J_K"]
        section = dict(lead_W_K=.002,lead_capacity_J_K=.015)
        first["lead_sections"] = [section,section]
        self.rod["probe_ranges"] = [dict(lead_sections=[{},dict(lead_W_K=[.00199,.00202])]),{}]
        saved = copy.deepcopy(self.case)
        self.cover["material_resolution"] = .012
        cells = self.cells()
        kept = False
        for cell in cells:
            a,b = cell["rod_ranges"]["capacity_J_m_K"]
            c,d = cell["probe_ranges"][0]["lead_sections"][1]["lead_W_K"]
            self.assertLessEqual(max((b-a)/a,(d-c)/c),.012)
            kept |= a<=self.capacity<=b and c<=.002<=d
        self.assertTrue(kept)
        self.assertEqual(self.rod,saved["loaded_cover"]["rod"])

    def test_opposite_capacities(self):
        runs = self.case["runs"]
        for run,c in zip(runs,self.bounds):
            f = run["frequency_Hz"]
            model = dict(self.rod,kind="fin_impedance",frequency_Hz=[f],
                         capacity_J_m_K=c,response_ratio=[3,2,0])
            x,y,_ = solve(model)["response_ratio"][0]
            for key in ("span","bead"):
                for row in run[key]:
                    a,b = row[:2]
                    scale = 1.02*complex(x,y)
                    if key=="bead":
                        a,b = [t*1.00002-.12 for t in (a,b)]
                        scale = 1.
                    signal = .015*scale*np.exp(1j*np.pi*f*(a+b))*np.sinc(f*(b-a))
                    row[2] = float(20+signal.real)
            self.case["runs"] = [run]
            singleton = dict(self.rod,capacity_J_m_K=c,rod_ranges={})
            point = solve(dict(self.case,loaded_cover=dict(self.cover,rod=singleton)))
            self.assertEqual(point["loaded_cover"]["cells"][0]["midpoint"],"witness")
            self.assertTrue(any(a<=c<=b for a,b in
                                (cell["rod_ranges"]["capacity_J_m_K"] for cell in self.cells())))
        self.case["runs"] = runs
        self.assertEqual(self.cells(),[])
        del self.cover["material_resolution"]
        self.assertTrue(self.cells())

    def test_fixed_and_invalid(self):
        del self.rod["rod_ranges"]
        self.assertEqual(self.cells()[0]["midpoint"],"witness")
        for bad in (0,-1,True):
            self.cover["material_resolution"] = bad
            with self.assertRaises(ValueError):
                self.cells()
