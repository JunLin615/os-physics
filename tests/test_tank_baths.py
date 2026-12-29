import unittest

import numpy as np

from benchmarks.tank_bath import generate
from benchmarks.tank_baths import case
from os_physics._fluid import Fluid
from os_physics._tank_wall import _history
from os_physics.tank_baths import _pool, solve


class TankBaths(unittest.TestCase):
    def test_recovery_and_independent_holdout(self):
        data = case()
        data["bath_shifts_K"].pop(1)
        data["probabilities"] = [.6,.4]
        report = solve(**data)
        nominal,spread = report["scenarios"]
        self.assertEqual(nominal["rank"],5)
        cov = np.array(report["summary"]["covariance_J2"])
        self.assertLess(cov[0,1],0.)
        self.assertGreater(np.linalg.eigvalsh(cov)[0],0.)
        self.assertAlmostEqual(nominal["holdout"]["total_J"][0],sum(nominal["holdout"]["exported_J"]))
        np.testing.assert_allclose(list(nominal["parameters"].values()),[.008,6.,2.,.4,.04],rtol=1e-7)
        _,rows = generate(ambient=296.)
        hold = nominal["holdout"]
        np.testing.assert_allclose(hold["imbalance_J"],0.,atol=1e-9)
        for j,k in enumerate(("exported_J","bath_loss_J"),3):
            np.testing.assert_allclose(hold[k],np.diff(np.array(rows)[:,j]),atol=1e-8)
        self.assertLess(spread["chi_square"],.001)
        self.assertLess(spread["parameters"]["loss_W_K"],.0393)
        self.assertGreater(sum(spread["holdout"]["exported_J"])-sum(hold["exported_J"]),.1)

    def test_no_excitation_and_domain(self):
        data = case()
        data.update(probabilities=[1.],inlet_K=[310.,310.],bath_shifts_K=[[0,0,0]])
        for run in data["training"]:
            run.update(bath_K=310.,wall_K=[310.]*16,probe_K=[310.]*16)
        result = solve(**data)["scenarios"][0]
        self.assertEqual(result["rank"],0)
        self.assertEqual(result["status"],"unresolved")
        self.assertNotIn("holdout",result)
        data["bath_shifts_K"] = [[0,0,-7]]
        with self.assertRaisesRegex(ValueError,"bath"):
            solve(**data)

    def test_leak_tangent(self):
        data = case()
        t = np.arange(5.)
        table = Fluid(**data["fluid"])
        streams = [(t,np.array(r[:5])) for r in data["rates_kg_s"]]
        x = np.log([.008,6.,2.,.4,.04])

        def model(delta):
            return _history(t,streams,table.enthalpy([300.,320.]),table,310.,
                            np.array([1.,1.,0.,0.]),x+[0,0,0,0,delta],
                            bath=dict(temperature_K=320.,conductance_W_K=.04))

        diff = (model(1e-4)[1]-model(-1e-4)[1])/2e-4
        np.testing.assert_allclose(model(0)[2][:,:,4],diff,atol=1e-8)

    def test_thermal_budget_tangents(self):
        data = case()
        t = np.arange(5.)
        table = Fluid(**data["fluid"])
        streams = [(t,np.array(r[:5])) for r in data["rates_kg_s"]]
        x = np.log([.008,6.,2.,.4,.04])

        def audit(point):
            ledger = dict(samples=t)
            _history(t,streams,table.enthalpy([300.,320.]),table,310.,
                     np.array([1.,1.,0.,0.]),point,audit=ledger,
                     bath=dict(temperature_K=296.,conductance_W_K=.04))
            return ledger

        result = audit(x)
        for j,step in enumerate(np.eye(5)*1e-4):
            high,low = audit(x+step),audit(x-step)
            for heat,key in (("exported_J","gradient"),("bath_loss_J","bath_gradient")):
                np.testing.assert_allclose((high[heat]-low[heat])/2e-4,result[key][:,j],atol=1e-7)

    def test_mixture_and_unresolved_weight(self):
        rows = [dict(status="fitted",holdout=dict(total_J=[i,-i],covariance_J2=i*np.eye(2)))
                for i in [1.,3.]]
        weights = np.array([.25,.75])
        result = _pool(rows,weights)
        np.testing.assert_allclose(result["mean_J"],[2.5,-2.5])
        np.testing.assert_allclose(result["covariance_J2"],[[3.25,-.75],[-.75,3.25]])
        rows[0] = dict(status="unresolved")
        result = _pool(rows,weights)
        self.assertEqual(result["unresolved_probability"],.25)
        self.assertNotIn("mean_J",result)
