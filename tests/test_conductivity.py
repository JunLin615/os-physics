import json
from pathlib import Path
import unittest

import numpy as np
from scipy.optimize import brentq

from benchmarks.conductivity import slab, compare
from os_physics import solve


class Conductivity(unittest.TestCase):
    def test_slab(self):
        a, b = compare(1), compare(4)
        self.assertLess(b["worst_error_K"], a["worst_error_K"]/8)
        self.assertLess(abs(b["mean_rise_K"]-b["exact_K"]), .001)
        self.assertLess(abs(b["balance_W"]), 1e-10)

    def test_pulse(self):
        model = json.loads((Path(__file__).parents[1]/"examples/assembly-pulse.json").read_text())
        model.update(conductivity_law=dict(reference_K=[300], slope_W_mK2=[-1],
                                           range_K=[[280, 380]]),
                     fixed_K={"0":300, "2":300, "3":300})
        result = solve(model)
        previous = 0
        for i, source in enumerate([.75, 0]):
            def residual(rise):
                return ((100-rise/4)*.001/6*rise + 4e6*1e-9/24*(rise-previous)/.01 - source)
            previous = brentq(residual, 0, 80)
            self.assertAlmostEqual(result["history_K"][i+1][1], 300+previous)
            self.assertLess(abs(result["intervals"][i]["imbalance_J"]), 1e-12)
        self.assertAlmostEqual(result["cell_conductivity_W_mK"][0], 100-previous/4)
        self.assertAlmostEqual(result["flux_W_m2"][0][0], -(100-previous/4)*previous/.001)

    def test_enclosure_and_limits(self):
        model = slab(1)
        model["radiation"] = [dict(faces=model["triangles"], emissivity=.8, surroundings_K=300)]
        result = solve(model)
        self.assertLess(abs(result["balance_W"]), 1e-10)
        self.assertGreater(result["radiation"][0]["heat_W"], 0)
        model["conductivity_law"]["range_K"] = [[290, 310]]
        with self.assertRaisesRegex(ValueError, "outside conductivity range"):
            solve(model)
        model["conductivity_law"]["slope_W_mK2"] = [-1]
        with self.assertRaisesRegex(ValueError, "positive k"):
            solve(model)

    def test_two_materials(self):
        model = slab(1)
        structure = model["structure"]
        structure["materials"] *= 2
        structure["material_ids"] = [0, 1]*3
        model.update(conductivity_W_mK=[1, 1.2], reference_K=275,
                     conductivity_law=dict(reference_K=[300, 310], slope_W_mK2=[.02, .02],
                                           range_K=[[290, 400], [300, 380]]))
        values = solve(model)
        np.testing.assert_allclose(values["temperature_K"], solve(slab(1))["temperature_K"])
        model["conductivity_law"]["range_K"][0] = [290, 299]
        model["conductivity_law"]["reference_K"][0] = 295
        with self.assertRaisesRegex(ValueError, "no common"):
            solve(model)
