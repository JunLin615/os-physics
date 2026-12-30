from fractions import Fraction as Q
import json
from pathlib import Path
import unittest

from benchmarks.fin_clock_material import compare, FIELDS
from benchmarks.fin_clock_trial import material


class ClockTrial(unittest.TestCase):
    def test_admissible_material(self):
        rod = dict(a=1., b=.1)
        point = material(rod, .1, [0., -.1, 5., 0.], ["a", "b"])
        self.assertLess(point["a"], 1.1)  # Rounded 1.1 is outside.
        self.assertAlmostEqual(point["b"], .09)
        with self.assertRaises(ValueError):
            material(rod, .1, [0., 0., 0., 0.], ["a", "b"])
        with self.assertRaises(ValueError):
            compare(trial=True)

    def test_split_clock_material_witness(self):
        rod = json.loads((Path(__file__).parents[1]/"examples/fin_channels.json").read_text())
        relative = 7e-5
        result = compare(relative, budget=0, coherent=True, trial=True)
        candidate = result["material_trial"]
        base = rod["loaded_cover"]["rod"]
        for key in FIELDS:
            self.assertLessEqual(abs(Q(candidate["coefficients"][key])/Q(base[key])-1),
                                 Q(relative))
        self.assertEqual(result["generated"]["pending"], 1)
        self.assertLess(candidate["upper_uK"], 1.)
        self.assertGreater(candidate["upper_uK"], candidate["tangent_uK"])
        point = candidate["fit"]["delay_s_ppm_shift_s"]
        for x, a, b in zip(point, [.1, 0., -.5], [.14, 40., .5]):
            self.assertTrue(a <= x <= b)
        for run in candidate["fit"]["runs"]:
            errors = run["continuum_errors_uK"]
            self.assertEqual(len(errors), 12)
            self.assertAlmostEqual(max(map(abs, errors)), run["fitted_max_uK"], places=6)
            self.assertLess(max(map(abs, errors)), run["with_error_uK"])
