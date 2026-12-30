import cmath
import math
import unittest

import numpy as np

from benchmarks.fin_switch import compare, integrate
from os_physics.fin_switch import window_response


class SwitchedReadout(unittest.TestCase):
    def test_memory_through_two_close_changes(self):
        windows = [(-.5,.8),(.8,1.),(1.,1.3),(1.3,2.),(2.,3.)]
        cuts = [.8,.85,1.2]
        settings = [(1.,.4),(3.,.5),(.5,.7),(2.,.8)]
        response = np.array(window_response(.2,windows,cuts,settings))
        for z in (1.,1j):
            independent = integrate(.2,windows,cuts,settings,z)
            np.testing.assert_allclose((z*response).real,independent,rtol=0,atol=1e-10)
        combined, = window_response(.2,[(-.5,3.)],cuts,settings)
        self.assertAlmostEqual(combined,sum((b-a)*y for (a,b),y in zip(windows,response))/3.5)

    def test_direct_path_erases_memory(self):
        settings = [(4.,1.),(2.,0.),(1.,1.)]
        a,b = window_response(.25,[(-1.,0.),(0.,1.)],[-1.,0.],settings)
        s = 2j*math.pi*.25
        self.assertAlmostEqual(a,2*(1-cmath.exp(-s))/s)
        harmonic = 1/(1+s)
        self.assertAlmostEqual(b,harmonic*(cmath.exp(s)-1)/s+(2-harmonic)*(1-math.exp(-1)))

    def test_invalid(self):
        for f,w,c,p in [(0,[],[],[(1,1)]),(1,[(1,1)],[],[(1,1)]),
                        (1,[],[1,1],[(1,1)]*3),(1,[],[1],[(1,1)]),
                        (1,[],[],[(1,-1)]),(1,[],[],[(True,0)]),
                        (1,[],[math.inf],[(1,1)]*2)]:
            with self.assertRaises(ValueError):
                window_response(f,w,c,p)

    def test_two_frequencies(self):
        runs = compare()
        self.assertEqual(len(runs),2)
        for run in runs:
            self.assertEqual(len(run["target_ac_K"]),12)
            fits = run["fits"]
            self.assertLess(fits["continuous"]["fixed_max_uK"],1e-3)
            self.assertLess(fits["network"]["fixed_max_uK"],1.)
            for key in ("reset","constant"):
                self.assertGreater(fits[key]["fitted_max_uK"],1.)
                self.assertLess(fits[key]["fitted_max_uK"],fits[key]["fixed_max_uK"])
