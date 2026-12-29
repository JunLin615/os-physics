import unittest

import numpy as np

from benchmarks.tank_split import case
from os_physics._fluid import Fluid
from os_physics._tank_wall import _history
from os_physics.tank_scale import solve


class TankSplit(unittest.TestCase):
    def test_shared_split_with_profiled_meter_zero(self):
        data, truth = case()
        data["holdout"]["wall_K"] = [300.] * 16
        result = solve(**data)
        self.assertEqual(result["rank"], 13)
        self.assertAlmostEqual(result["profiled_zero_W"], .16)
        self.assertGreater(result["zero_std_W"], 0.)
        expected = np.linspace(.1575, .0825, 16)
        np.testing.assert_allclose(result["wall_share"], [expected]*3)
        self.assertTrue(np.all(np.asarray(result["wall_share_std"]) > 0))
        hold = result["holdout"]
        heat = hold["heat"]
        self.assertAlmostEqual(heat["total_exported_J"], truth)
        self.assertAlmostEqual(heat["export_loss_covariance_J2"][0][0]**.5, .38189748, places=5)
        np.testing.assert_allclose(heat["imbalance_J"], 0., atol=1e-9)
        np.testing.assert_allclose(hold["input_J"]["wall"], expected*heat["heater_J"])

    def test_total_meter_does_not_anchor_holdout_split(self):
        data, _ = case(separate=True)
        result = solve(**data)
        self.assertEqual(result["status"], "unresolved")
        self.assertEqual(result["rank"], 13)
        self.assertIn("share_3", result["candidate"])
        self.assertNotIn("holdout", result)

    def test_invalid_split(self):
        data, _ = case()
        data["training"][0]["wall_share"] = [.1]*16
        with self.assertRaisesRegex(ValueError, "wall_share"):
            solve(**data)
        data["training"][0].pop("wall_share")
        data["efficiency_fit"]["wall_weights"][0][0] = [1.1, -.1]
        with self.assertRaisesRegex(ValueError, "wall_weights"):
            solve(**data)

    def test_redistribution_tangent(self):
        data, _ = case()
        table = Fluid(**data["fluid"])
        t = np.array([0., .1, .8, 2.])
        streams = [(t, np.array(r[:4])) for r in data["rates_kg_s"]]

        def evaluate(log_share):
            audit = dict(samples=t)
            share = np.exp(log_share)*np.array([1., .6, .8])
            q = np.array([7., 0., 5.])
            params = np.log([.008, 6., 2., .4, .04, 1.04, 1.0506, .9, np.exp(log_share)])
            _, y, j, _ = _history(
                t, streams, table.enthalpy([300., 320.]), table, 310., np.array([1., 1., 0., 0.]),
                params, audit=audit, bath=dict(temperature_K=296., conductance_W_K=.04),
                drift=np.linspace(-1, 1, len(t)), heater=q*(1-share), wall_heater=q*share,
                log_power_jac=np.tile([1., 0.], (3, 1)), wall_share_jac=np.c_[np.zeros(3), share])
            return y, j, audit

        x = np.log(.15)
        _, jac, audit = evaluate(x)
        y1, _, high = evaluate(x+1e-4)
        y0, _, low = evaluate(x-1e-4)
        np.testing.assert_allclose(jac[:, :, -1], (y1-y0)/2e-4, atol=1e-7)
        for heat, key in (("exported_J", "gradient"), ("bath_loss_J", "bath_gradient")):
            np.testing.assert_allclose((high[heat]-low[heat])/2e-4, audit[key][:, -1], atol=1e-7)
