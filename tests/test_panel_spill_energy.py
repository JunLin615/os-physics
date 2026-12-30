from fractions import Fraction as F
import unittest
from unittest.mock import patch

from benchmarks.panel_heater_spill import spill_cost
from benchmarks.panel_joint_readout import joint
from test_panel_joint_readout import case


class IntegratedSpill(unittest.TestCase):
    def test_extremal_rectangular_pulse(self):
        # Gain 2, fraction 1/4 gives 0.05 W peak. A 10 mJ limit
        # permits a full-amplitude burst for 0.2 s at any time.
        for shape in ((), (9000, 5510, .03)):
            def cost(t, energy=None):
                return spill_cost(.51, t, 2, F(1, 4), *shape, energy_J=energy)
            self.assertEqual(cost(1, F(1, 100)), cost(F(1, 5)))
            self.assertEqual(cost(.1, F(1, 100)), cost(.1))
            self.assertEqual(cost(1, 0.), 0)
            for bad in (-1., float("inf"), float("nan")):
                with self.assertRaises(ValueError):
                    cost(1, bad)

    @patch("benchmarks.panel_joint_readout.rebuild", return_value={"a": [0., 0., 0.]})
    def test_zero_energy_restores_original_costs(self, _):
        cal, records = case()
        def run(**kwargs):
            return joint(cal, records, .0001, neighborhood_radii=[0.]*5,
                         causal=True, fraction_allowance=0., holdout_s=[.01],
                         **kwargs)["neighborhood"]
        original = run()
        zero = run(spill_fraction=1e-5, spill_energy_J=0.)
        self.assertEqual(zero["causal"], original["causal"])
        self.assertEqual(zero["remaining_K"], original["remaining_K"])
        with self.assertRaises(ValueError):
            run(spill_energy_J=.01)
