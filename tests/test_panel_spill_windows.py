from fractions import Fraction as F
import unittest
from unittest.mock import patch

from benchmarks.panel_heater_spill import energy_lines, spill_cost, spill_integral, spill_levels
from benchmarks.panel_joint_readout import joint
from test_panel_joint_readout import case


class TimeCaps(unittest.TestCase):
    def test_best_burst_arrives_later(self):
        windows = [(0, 1, .5), (2, 3, 1.)]
        levels = spill_levels(3, 1, windows)
        # 125 mJ buys one second at 100 mW, then half a second
        # at 50 mW. A sample in the gap has seen only the first window.
        self.assertEqual(spill_integral(levels, F(1, 8)), F(9, 8))
        self.assertEqual(spill_integral(spill_levels(2, 1, windows), F(1, 8)), F(1, 4))
        self.assertEqual(spill_integral(levels, None), F(5, 4))
        for bad in ([], [(0, 1, 1), (.5, 2, 1)], [(0, 1, 2)], [(-1, 2, .5)]):
            with self.assertRaises(ValueError):
                spill_levels(1, 1, bad)
        for t in (0, .5, 1.5, 2.5, 3):
            lines = energy_lines(.5, t, 1, 1, windows=windows)
            self.assertEqual(lines, energy_lines(.5, t, 1, 1, windows=iter(windows)))
            for q in (F(0), F(1, 10), F(1, 3), F(1)):
                cost = spill_cost(.5, t, 1, 1, windows=windows, energy_J=q*q)
                self.assertGreaterEqual(min(c+m*q for c, m in lines), cost)

    @patch("benchmarks.panel_joint_readout.rebuild", return_value={"a": [0., 0., 0.]})
    def test_causal_observation_before_first_window(self, _):
        cal, records = case()
        def run(**kw):
            return joint(cal, records, .0001, neighborhood_radii=[0.]*5,
                         causal=True, fraction_allowance=0., **kw)["neighborhood"]
        a = run()
        b = run(spill_fraction=.001, spill_windows=[(.02, .03, 1.)])
        self.assertEqual(a["causal"], b["causal"])
        self.assertGreater(b["spill_cost_K"][0], 0.)
