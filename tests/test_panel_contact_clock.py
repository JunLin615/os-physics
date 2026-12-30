from fractions import Fraction as F
import unittest

from benchmarks.panel_contact_clock import study, witness


class ContactClock(unittest.TestCase):
    def test_common_observation(self):
        row = dict(lag_s=.003, off_s=.05, step_K=[3.], delayed_K=[[2.], [1.]],
                   bias_K=[0., 0.])
        data = dict(endpoints=[[row], [row]], jump_s=[[.01]]*2, times_s=[.1],
                    relative=.05, cap=.01, allowance_K=.00025)
        exact = dict(gains=["1", "1", "1", "1"], bias_K=["0", "0"], difference_K=["0"])
        hit = dict(off_s=[.05]*2, lag_s=[.003]*2, jump_s=[.01]*2, rational=exact)
        self.assertEqual(F(witness(data, hit, .05, 0.)[0]), 2)
        with self.assertRaises(ValueError):
            witness(data, hit, .05002, .00001)
        exact["difference_K"] = ["1/1000000"]
        with self.assertRaises(ArithmeticError):
            witness(data, hit, .05, 0.)

    def test_excluded(self):
        observations = dict(switch=10., short=10., cooling=10., final=10.)
        result = study(dict(observations_K=observations, allowance_K=.00025), ny=4, nz=4)
        self.assertIn("skipped", result)
        self.assertNotIn("pulse", result)
