import itertools
import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


def example(name="gate_range"):
    return json.loads((Path(__file__).parents[1]/f"examples/fin_{name}.json").read_text())


class GateRanges(unittest.TestCase):
    def test_calibration_vertices(self):
        a = example()
        result = solve(a)["windows"]
        self.assertLess(result[0]["parameter_bound_K"][1], .006)
        limits = a.pop("probe_ranges")[0]
        a["nodes"] = 16
        for point in itertools.product(*limits.values()):
            a["probes"][0].update(zip(limits,point))
            for trial, nominal in zip(solve(a)["windows"],result):
                delta = abs(np.subtract(trial["mean_K"],nominal["mean_K"]))
                self.assertTrue(np.all(delta < nominal["parameter_bound_K"]))

    def test_steady_step_entire_span(self):
        # At long times the mean system closes on two unit conductances
        # in series to ambient, in parallel with a unit rod loss.
        probe = dict(span_m=[0.,1.], capacity_J_K=1., contact_W_K=1., lead_W_K=1.)
        a = dict(kind="fin_gate", length_m=1., axial_W_m_K=.1, capacity_J_m_K=1.,
                 side_W_m_K=1., probes=[probe], times_s=[0.,201.], power_W=[1.],
                 windows_s=[[200.,201.]], nodes=32, probe_ranges=[{"lead_W_K":[.9,1.1]}])
        gate = solve(a)["windows"][0]
        self.assertAlmostEqual(gate["mean_K"][0], 1/3, places=9)
        self.assertGreater(gate["parameter_bound_K"][0], 1/2.8-1/3)

    def test_fixed(self):
        a = example()
        for w in solve(dict(a, probe_ranges=[{},{}]))["windows"]:
            self.assertEqual(w["parameter_bound_K"], [0.,0.])

    def test_clock_composition(self):
        a = example("timed")
        nominal = solve(a)["outer_K"]
        a["rod"]["probe_ranges"] = example()["probe_ranges"]
        lo, hi = solve(dict(a,nodes=32))["outer_K"]
        self.assertTrue(.0077 < lo < nominal[0] < nominal[1] < hi < .008)
        self.assertLess(solve(a)["outer_K"][0], 0.)
        limits = a["rod"].pop("probe_ranges")[0]
        for i in range(2):
            a["rod"]["probes"][0].update({k:v[i] for k,v in limits.items()})
            trial = solve(a)["outer_K"]
            self.assertTrue(lo < trial[0] <= trial[1] < hi)
