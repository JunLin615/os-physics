import unittest

import numpy as np

from os_physics import solve
from os_physics.photonics import with_pulse


class Pulse(unittest.TestCase):
    def setUp(self):
        self.case = dict(kind="thermal",power_W=[1,0],times_s=[0,.5,2,4],
                         initial_K=[300]*2,capacity_J_K=[1]*2)
        self.calc = dict(input=dict(task="polarpulse",stack=dict(layers=[{},{}])),
                         result=dict(layer_J_m=[2,3],incident=dict(energy_J_m=8),
                                     transmitted=dict(energy_J_m=2),reflected=dict(energy_J_m=1),
                                     absorbed_J_m=5,balance_error_J_m=0))
        self.args = dict(width_m=.1,counts=[3,1,0],layer_nodes=[1,0],
                         source="synthetic",tolerance_J_m=1e-14)

    def test_mapping(self):
        c = with_pulse(self.case,self.calc,**self.args)
        np.testing.assert_allclose(c["extra_power_W"],[[1.8,1.2],[.2,2/15],[0,0]])
        np.testing.assert_allclose(solve(c)["temperature_K"],[305.2,300.8])
        with self.assertRaisesRegex(ValueError,"existing"):
            with_pulse(c,self.calc,**self.args)
        self.args["layer_nodes"] = [1,1]
        np.testing.assert_allclose(solve(with_pulse(self.case,self.calc,**self.args))["temperature_K"],
                                   [304,302])

    def test_bad_inputs(self):
        for kw in (dict(width_m=0),dict(counts=[1,2]),dict(counts=[0,True,1]),
                   dict(layer_nodes=[0]),dict(layer_nodes=[0,2])):
            with self.assertRaises(ValueError):
                with_pulse(self.case,self.calc,**dict(self.args,**kw))
        for kw in (dict(layer_J_m=[2,2]),dict(layer_J_m=[-1,6]),dict(balance_error_J_m=.1),
                   dict(warnings=["flux_unresolved"]),dict(transmitted=dict(energy_J_m=1))):
            with self.assertRaises(ValueError):
                with_pulse(self.case,dict(self.calc,result=dict(self.calc["result"],**kw)),**self.args)
