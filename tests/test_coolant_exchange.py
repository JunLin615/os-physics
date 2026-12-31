"""Analytic two-body cooling and synthetic transport with class enthalpy."""
import unittest

import numpy as np

from os_physics import coolant_bubbles as gas
from test_coolant_bubbles import tube


def hot():
    case = tube()
    case.update(exchange=dict(liquid_K=[290.,295.,300.,305.], liquid_cp_J_kgK=4000.,
                              relaxation_s_inv=[4.,.7]), gas_K=340.,
                initial_kg=[[0.,1e-7]]*4)
    for cmd in case["commands"]:
        cmd.update(inlet_K=310., inlet_class_K=[350.,320.])
    return case


class Heating(unittest.TestCase):
    def test_decay(self):
        case = hot()
        case.update(commands=[dict(duration_s=.4,flow_m3_s=0.,inlet_kg=[0.,0.],inlet_K=300.)],
                    max_step_s=.4, separation_s_inv=[0.,0.])
        row = next(gas.history(**case))
        ratio = 1e-7*287*3.5/100
        delta = 50*np.exp(-.7*.4*(1+ratio))
        liquid = 290+ratio*(50-delta)/(1+ratio)
        self.assertAlmostEqual(row["exchange"]["liquid_K"][0],liquid,11)
        self.assertAlmostEqual(row["mixture"]["gas_K"][0],liquid+delta,11)
        self.assertAlmostEqual(row["void_fraction"][0],1e-7*287*(liquid+delta)/2.5,13)

    def test_enthalpy(self):
        case = hot()
        first, last = gas.history(**case)
        for row in (first,last):
            x = row["exchange"]
            self.assertLess(abs(x["energy_error_J"]),2e-8)
            err = (np.sum(np.array(x["change_J"])[:,:2])+sum(x["outlet_J"][:2])
                   -sum(x["inlet_J"][:2])+np.sum(x["separated_J"])-np.sum(x["heat_to_gas_J"]))
            self.assertLess(abs(err),1e-13)
        self.assertGreater(np.sum(first["exchange"]["separated_J"]),0.)
        self.assertGreater(sum(first["coalesced_kg"]),0.)
        case["exchange"].update({k:first["exchange"][k] for k in ("liquid_K","class_K")})
        case.update(initial_kg=first["mixture"]["cell_kg"], commands=case["commands"][1:])
        resumed = next(gas.history(**case))
        np.testing.assert_allclose(resumed["mixture"]["gas_K"],last["mixture"]["gas_K"],
                                   rtol=1e-12)
