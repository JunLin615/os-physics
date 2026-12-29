import unittest

import numpy as np

from benchmarks.tank_drift import experiment
from benchmarks.tank_scale import case, observations
from os_physics._fluid import Fluid
from os_physics._tank_wall import _history
from os_physics.tank_scale import solve


class TankScale(unittest.TestCase):
    def test_four_anchor_combinations(self):
        for heated in (True,False):
            for weighed in (True,False):
                with self.subTest(heated=heated,weighed=weighed):
                    data = case(heated,weighed)
                    result = solve(**data)
                    self.assertEqual(result["status"],"fitted")
                    self.assertEqual(result["rank"],6+heated)
                    self.assertEqual(result["heat_resolved"],heated)
                    self.assertEqual(result["flow_resolved"],weighed)
                    self.assertLess(result["chi_square"],1e-12)
                    self.assertAlmostEqual(result["parameters"]["drift_gain"],1.04)
                    self.assertEqual("rates_kg_s" in result,weighed)
                    self.assertEqual("cp_scale_k" in result,heated and weighed)
                    rates = np.array(data["rates_kg_s"])*1.02*1.04**np.array(data["drift_shape"])
                    if weighed:
                        np.testing.assert_allclose(result["rates_kg_s"],rates)
                        self.assertGreater(min(result["gain_std"]),0.)
                        if heated:
                            self.assertAlmostEqual(result["cp_scale_k"],1.03)
                    hold = result["holdout"]
                    self.assertEqual("heat" in hold,heated)
                    heat = hold["heat" if heated else "heat_over_fk"]
                    rows = observations(rates,296.,data["holdout"]["heater_W"])
                    np.testing.assert_allclose(hold["fluid_K"],rows[1:,0],atol=1e-8,rtol=0.)
                    factor = 1 if heated else 1.02*1.03
                    for j,key in enumerate(("exported_J","bath_loss_J"),3):
                        np.testing.assert_allclose(np.array(heat[key])*factor,
                                                   np.diff(rows[:,j]),rtol=0.,atol=1e-8)
                    np.testing.assert_allclose(heat["imbalance_J"],0.,atol=1e-9)

    def test_tangents(self):
        data = case()
        t = np.array([0.,.2,.8,2.,3.])
        streams = [(t,np.array(r[:len(t)])) for r in data["rates_kg_s"]]
        table = Fluid(**data["fluid"])
        x = np.log([.008,6.,2.,.4,.04,1.04,1.0506])

        def evaluate(point):
            ledger = dict(samples=t)
            _,y,j,_ = _history(t,streams,table.enthalpy([300.,320.]),table,310.,
                               np.array([1.,1.,0.,0.]),point,audit=ledger,
                               bath=dict(temperature_K=296.,conductance_W_K=.04),
                               drift=np.linspace(-1,1,len(t)),heater=np.array([8.,8.,0.,2.]),
                               wall_heater=np.array([0.,1.,.2,.3]))
            return y,j,ledger

        _,jac,audit = evaluate(x)
        for j in (5,6):
            step = np.eye(7)[j]*1e-4
            y1,_,high = evaluate(x+step)
            y0,_,low = evaluate(x-step)
            np.testing.assert_allclose(jac[:,:,j],(y1-y0)/2e-4,atol=1e-7)
            for heat,key in (("exported_J","gradient"),("bath_loss_J","bath_gradient")):
                np.testing.assert_allclose((high[heat]-low[heat])/2e-4,audit[key][:,j],atol=1e-7)

    def test_unresolved_and_bad_excitation(self):
        data = case()
        result = solve(**dict(data,drift_shape=[1.]*17))
        self.assertLess(result["rank"],7)
        self.assertEqual(result["status"],"unresolved")
        self.assertNotIn("holdout",result)
        with self.assertRaisesRegex(ValueError,"drift_shape"):
            solve(**dict(data,drift_shape=[1e6]*17))
        for power in ([-1]*16,[1000]*16,[1],[float("nan")]*16):
            data["training"][0]["heater_W"] = power
            with self.assertRaisesRegex(ValueError,"heater|inhomogeneous"):
                solve(**data)
        for run in data["training"]:
            run.pop("heater_W")
        with self.assertRaisesRegex(ValueError,"heated holdout"):
            solve(**data)

    def test_common_anchor_errors_against_explicit_refits(self):
        data = case()
        data["anchor_scenarios"] = [[.5,.99,.96],[.5,1.01,1.]]
        study = solve(**data)
        result = study["anchors"]
        # Refit in physical units with each actual mass and power. Scale
        # the heat-scale search box to keep the same normalized domain.
        rows,covs,gains,variances = [],[],[],[]
        for _,mass,power in data["anchor_scenarios"]:
            sample = case()
            sample["inventory_kg"] *= mass
            sample["bounds"]["heat_scale_fk"] = np.array(sample["bounds"]["heat_scale_fk"])*power
            for run in sample["training"]+[sample["holdout"]]:
                run["heater_W"] = np.array(run["heater_W"])*power
            fit = solve(**sample)
            heat = fit["holdout"]["heat"]
            rows.append([fit["flow_scale_f"],fit["cp_scale_k"],sum(heat["exported_J"]),
                         sum(heat["bath_loss_J"]),sum(heat["heater_J"])])
            covs.append(heat["export_loss_covariance_J2"])
            gains.append(fit["flow_scale_f"]*np.array(fit["relative_gain"]))
            variances.append(np.square(fit["gain_std"]))
            np.testing.assert_allclose(fit["holdout"]["fluid_K"],study["holdout"]["fluid_K"],
                                       atol=1e-8,rtol=0)
        np.testing.assert_allclose(result["values"],rows)
        np.testing.assert_allclose(result["between_covariance"],np.cov(np.transpose(rows),ddof=0))
        np.testing.assert_allclose(np.array(result["within_covariance"])[2:4,2:4],np.mean(covs,axis=0))
        np.testing.assert_allclose(np.square(result["gain_std"]),np.mean(variances,axis=0)+np.var(gains,axis=0))
        cov = np.array(result["covariance"])
        direction = np.array([0,0,-1,-1,1])
        self.assertAlmostEqual(np.sqrt(direction@cov@direction),.167927,places=5)
        self.assertGreater(cov[2,4],0)

    def test_bad_anchors(self):
        for anchors in ([[.4,1.,1.]],[[1.,0.,1.]],[[1.,1.,-1.]],[[1.,1.]],[[1.,1.,np.inf]]):
            with self.assertRaisesRegex(ValueError,"probability"):
                solve(**case(),anchor_scenarios=anchors)
        with self.assertRaisesRegex(ValueError,"both"):
            solve(**case(heated=False),anchor_scenarios=[[1.,1.,1.]])

    def test_split_heating_against_temperature_integration(self):
        data,rows = experiment()
        fit = solve(**data)
        self.assertAlmostEqual(fit["cp_scale_k"],1.03)
        self.assertAlmostEqual(fit["parameters"]["drift_gain"],1.04)
        hold = fit["holdout"]
        ledger = hold["input_J"]
        heat = hold["heat"]
        np.testing.assert_allclose(np.add(ledger["wall"],ledger["liquid"]),heat["heater_J"])
        np.testing.assert_allclose(np.add(heat["heater_J"],ledger["bypass"]),ledger["electrical"])
        for i,key in enumerate(("fluid_K","wall_K","probe_K")):
            np.testing.assert_allclose(hold[key],rows[1:,i],rtol=0,atol=1e-8)
        for i,key in enumerate(("exported_J","bath_loss_J"),3):
            np.testing.assert_allclose(heat[key],np.diff(rows[:,i]),rtol=0,atol=1e-8)
        np.testing.assert_allclose(heat["imbalance_J"],0,atol=1e-9)
        # A full-rank fit need not predict a changed efficiency schedule.
        for run in data["training"]+[data["holdout"]]:
            run["heater_efficiency"] = [.9]*16
        naive = solve(**data)
        self.assertEqual(naive["rank"],7)
        predicted = naive["holdout"]["heat"]
        error = sum(predicted["exported_J"])-rows[-1,3]
        self.assertLess(error,-5*np.sqrt(predicted["export_loss_covariance_J2"][0][0]))

    def test_split_input_limits(self):
        data = case()
        for key in ("heater_efficiency","wall_share"):
            for fraction in (-.01,1.01,np.nan):
                data["holdout"][key] = [fraction]*16
                with self.assertRaisesRegex(ValueError,key):
                    solve(**data)
            del data["holdout"][key]
        data["holdout"].update(wall_share=[1.]*16,heater_W=[1000.]+[0.]*15)
        with self.assertRaisesRegex(ValueError,"heater may leave"):
            solve(**data)
        for run in data["training"]:
            run["heater_efficiency"] = [0.]*16
        with self.assertRaisesRegex(ValueError,"heated holdout"):
            solve(**data)
