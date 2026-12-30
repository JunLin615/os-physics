"""Check separate grids against a step exponential and a one-cell global space."""
import json
from pathlib import Path
import unittest

import numpy as np

from benchmarks.bow_grid_ramp import study
from benchmarks.bow_heat_cells import study as step
from os_physics import solve


class GridRamp(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/bow_switch.json").read_text())
        self.spec = self.case.pop("switch")

    def test_zero_time(self):
        args = self.case, 2, 2, 3, 1
        run = study(*args, 0., ends_us=(.25,))
        ref = step(*args)
        for mode in ("coupled", "frozen"):
            row, = run[mode]
            self.assertLess(abs(row["balance_J"]), 1e-15)
            self.assertAlmostEqual(row["work_J"], ref[mode]["switch_work_J"], delta=1e-18)
            self.assertAlmostEqual(row["mean_change_rad"],
                                   ref[mode]["windows"][0]["mean_change_rad"], delta=1e-13)

    def test_single_cell(self):
        self.case.update(thickness_m=.0008, degree=3)
        self.spec.update(thermal_degree=3, lateral_degree=2, duration_us=.06,
                         ends_us=[.02, .1])
        expected = solve(dict(self.case, switch=self.spec))["switch"]
        run = study(self.case, 1, 3, 1, 3, .06, ends_us=(.02, .1))
        for mode in ("coupled", "frozen"):
            for a, b in zip(run[mode], expected[mode]["windows"], strict=True):
                for name in ("mean_change_rad", "work_J", "stored_change_J", "dissipation_J"):
                    self.assertAlmostEqual(a[name], b[name], delta=1e-14)
                np.testing.assert_allclose(a["end_delta_K"], b["end_delta_K"], atol=1e-11, rtol=0)

    def test_conflict(self):
        with self.assertRaises(ValueError):
            study(dict(self.case, switch=self.spec), 1, 2, 1, 2, .1)

    def test_similarity(self):
        # Preserve inertia/elastic, thermomechanical, diffusion and film ratios.
        s, t, e, b, c, d = 1.25, 1.75, .8, 1.15, .7, 1.12
        case = dict(self.case, width_m=s*self.case["width_m"],
                    thickness_m=s*self.case["thickness_m"], E_Pa=e*self.case["E_Pa"],
                    alpha_per_K=b*self.case["alpha_per_K"])
        for key, ratio in (("patches_m", s), ("normal_N_m3", e/s),
                           ("tangent_N_m3", e/s), ("delta_K", c)):
            case[key] = [ratio*v for v in self.case[key]]
        base = study(self.case, 2, 2, 3, 1, .06, ends_us=(.03, .1))
        h = e*b*b*d
        scaled = study(case, 2, 2, 3, 1, .06*t, ends_us=(.03*t, .1*t),
                       density_kg_m3=2700*e*(t/s)**2, reference_K=293.15*d,
                       mass_per_s=1e6/t, capacity_J_m3_K=2.4e6*h,
                       conductivity_W_m_K=150*h*s*s/t, film_W_m2_K=1e4*h*s/t)
        for mode in ("coupled", "frozen"):
            for x, y in zip(base[mode], scaled[mode], strict=True):
                for key in ("work_J", "dissipation_J", "stored_change_J"):
                    self.assertAlmostEqual(y[key], x[key]*e*s**3*(b*c)**2, delta=1e-16)
                self.assertAlmostEqual(y["mean_change_rad"], x["mean_change_rad"]*b*c,
                                       delta=1e-13)
                np.testing.assert_allclose(y["end_delta_K"], np.array(x["end_delta_K"])*c,
                                           atol=1e-10, rtol=0.)

    def test_material(self):
        for settings in (dict(reference_K=False), dict(capacity_J_m3_K=0), dict(mass_per_s=-1),
                         dict(density_kg_m3=0), dict(conductivity_W_m_K=-1), dict(film_W_m2_K=np.nan)):
            with self.assertRaises(ValueError):
                study(self.case, 1, 2, 1, 2, .1, **settings)
