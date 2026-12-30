from fractions import Fraction as F
import unittest
from unittest.mock import patch

from benchmarks.panel_heater_spill import energy_lines, spill_cost
from benchmarks.panel_sample_design import energy_boundary
from benchmarks.panel_joint_readout import joint
from test_panel_joint_readout import case


class EnergyBoundary(unittest.TestCase):
    def test_plateau_and_retained_rows(self):
        # Fix the scale variable at 1. Widths
        # min(2,4q) and min(4,q) absorb 5 or 3 K, q=sqrt(E).
        base = [([1, 0], 1), ([-1, 0], -1)]
        x = [[[5, 0], [3, 0]], [[0, 0], [0, 0]]]
        lines = [[[(2, 0), (0, 4)]]*2, [[(4, 0), (0, 1)]]*2]
        r = energy_boundary(base, x, lines, [1, 2])
        self.assertEqual(r["minimum_J"], [9., 9.])
        self.assertEqual(energy_boundary(base, x, lines, [1, 2], [1])["minimum_J"], [1., 1.])
        x[0][0][0] = 7
        self.assertIn("unresolved", energy_boundary(base, x, lines, [1, 2]))

    def test_upper_envelope_and_rounding(self):
        args = (.51, .02, 1.01, 3e-6, 9000, 5510, .03)
        for q in (F(0), F(1, 10**18), F(1, 20000), F(1, 1000)):
            bound = min(c+m*q for c, m in energy_lines(*args))
            self.assertGreaterEqual(bound, spill_cost(*args, energy_J=q*q))

    @patch("benchmarks.panel_joint_readout.rebuild", return_value={"a": [0., 0., 0.]})
    def test_zero_spill_cap_study_independent_of_boundary(self, _):
        cal, records = case()
        args = dict(energy_limit=True, holdout_s=[.01], neighborhood_radii=[0.]*5,
                    causal=True, fraction_allowance=0., spill_fraction=.005)
        def study(energy):
            r = joint(cal, records, .0001, spill_energy_J=energy, **args)
            return r["neighborhood"]["causal"]
        low, high = study(0.), study(1.)
        self.assertEqual(low["energy_boundary"], high["energy_boundary"])
        self.assertGreater(low["energy_boundary"]["minimum_J"][0], 0.)
        self.assertEqual(low["retained_boundary"]["minimum_J"], [0., 0.])
        self.assertTrue(low["conditionally_separated"])
        self.assertFalse(high["conditionally_separated"])
