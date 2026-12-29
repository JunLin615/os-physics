import unittest
import numpy as np

from benchmarks.tank_joint import case
from os_physics.calorimetry import solve


class JointLedger(unittest.TestCase):
    def test_shared(self):
        report = solve(**case())["mass_balance"]
        ledger = report["tank"]["attempts"][0]["ledger"]
        summary = ledger["test"]["joint"]
        c = np.asarray(summary["covariance_J2"])
        np.testing.assert_allclose(c,sum(np.asarray(summary[k+"_covariance_J2"])
                                         for k in ("flow","probe","wall")))
        self.assertAlmostEqual(summary["adjusted_minus_export_std_J"]**2,
                               c[1,1]+c[2,2]-2*c[1,2])
        self.assertLess(summary["adjusted_minus_export_std_J"],np.sqrt(c[1,1]+c[2,2]))
        self.assertEqual(summary["direction"],["positive","negative","negative"])
        self.assertEqual(ledger["total"]["joint"]["direction"][-1],"unresolved")
        gain = report["fit"]["attempts"][0]
        g = np.array(summary["export_flow_gradient"])
        self.assertAlmostEqual(g@gain["parameter_covariance"]@g,summary["combined_flow_std_J"]**2)
        self.assertAlmostEqual(c[2,2],summary["combined_flow_std_J"]**2
                               +ledger["test"]["thermal_parameter_std_J"]**2)
        # Raw test temperatures never enter the thermal fit. Some full-window
        # probe samples contribute to both raw heat and fitted wall parameters.
        self.assertEqual(c[0,2],0)
        self.assertGreater(abs(ledger["total"]["joint"]["covariance_J2"][0][2]),.001)

    def test_outlet_weights(self):
        from os_physics._tank_uncertainty import _outlet
        from os_physics._fluid import Fluid
        table = Fluid(source="synthetic",csv_text="T_K,cp_J_kgK\n290,900\n310,1150\n330,1200")
        t = np.array([-.1,.3,1.,1.7,2.])
        y = np.array([305.,312.,309.,311.,309.])
        s = np.array([0,.6,1.8,2])
        flow = np.array([.001,.003,.002,.002])
        edges = np.array([0.,1.,2.])
        derivative = _outlet(edges,t,y,[(s,flow)],table,[1.,0.],1.).toarray()
        knots = np.union1d(s,t[1:])
        def q(z):
            segments = table.energy(knots,np.full_like(knots,300),np.interp(knots,t,z),
                                    np.interp(knots,s,flow),(0.,0.))
            return np.add.reduceat(segments,[0,np.searchsorted(knots,1.)])
        for i,row in enumerate(1e-4*np.eye(len(t))):
            np.testing.assert_allclose(derivative[:,i],(q(y+row)-q(y-row))/2e-4,atol=1e-8)
