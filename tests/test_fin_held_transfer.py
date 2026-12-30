import unittest

import numpy as np
from scipy.integrate import quad

from benchmarks.fin_held_transfer import on_ticks, compare
from benchmarks.fin_memory import C, RHO, M, transfer


class HeldTransfer(unittest.TestCase):
    def test_quadrature(self):
        ticks = np.array([0,2,4,7,9,16,24,57,70,110,305])
        d, alpha = .007, 15/(RHO*C)
        for tick in (82000,98000):
            t = ticks*tick/1e6
            a = 1+np.sin(t)
            found, _ = transfer(t, a, d, alpha, tick)

            def integrand(age, end):
                level = np.interp(end-age, t, a)
                return (level*d/np.sqrt(4*np.pi*alpha*age**3)
                        *np.exp(-d*d/(4*alpha*age)-alpha*M*M*age))

            expected = [0.] + [quad(integrand, 0, u, args=(u,), points=u-t[1:i],
                                     epsabs=1e-12, epsrel=1e-12)[0] for i,u in enumerate(t) if i]
            np.testing.assert_allclose(found, expected, atol=2e-12, rtol=0)

    def test_updated_slots(self):
        x = np.zeros(4)
        run = (np.array([0.,.2,.4,.6]),x,x)
        (t,_,_), info = on_ticks(run, 82000, ".04", [4], 100)
        self.assertEqual(info["origin_s"], "-21/500")
        np.testing.assert_array_equal(t, [0.,.164,.328,.574])
        rows = [dict(period_us=82000,phase_s=".04",lost_ticks=[4])]*2
        result = compare([run,run],rows,82000,100,(1,1),2)
        self.assertEqual(result["reference"]["lower_K"], 0.)

    def test_reject(self):
        x = np.zeros(4)
        run = (np.array([0.,.2,.4,.6]),x,x)
        for phase, losses in [(".0002", []), (".04",[0,1]), (".09",[]), (".04",[1,1])]:
            with self.assertRaises(ValueError):
                on_ticks(run, 82000, phase, losses, 100)
        with self.assertRaises(ValueError):
            transfer(run[0],x,.007,1e-6,82000)
