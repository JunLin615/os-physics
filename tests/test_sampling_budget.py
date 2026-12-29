import unittest
import numpy as np
from scipy.integrate import quad

from os_physics.exposure_sampling import interpolation_budget


class Budget(unittest.TestCase):
    def test_saturating_parabola(self):
        t = np.array([0,.25,.5,1])
        r = interpolation_budget(times_s=t, window_s=[.2,.625], frequencies_Hz=[0],
                                 amplitude_bounds_m=[1], residual_acceleration_m_s2=2)
        def error(x):
            return np.interp(x,t,t*t)-x*x

        def moment(n):
            return quad(lambda x:error(x)**n,.2,.625,points=[.25,.5])[0]/.425
        self.assertAlmostEqual(r['mean_error_bound_m'], moment(1))
        self.assertAlmostEqual(r['std_error_bound_m'], np.sqrt(moment(2)))
        self.assertAlmostEqual(r['peak_error_bound_m'], error(.625))

    def test_alias_and_refine(self):
        def budget(n):
            return interpolation_budget(times_s=np.linspace(0,1,n+1), window_s=[0,1],
                                        frequencies_Hz=[1], amplitude_bounds_m=[1])
        self.assertEqual(budget(1)['peak_error_bound_m'], 2)
        self.assertAlmostEqual(budget(8)['peak_error_bound_m'], np.pi**2/128)
        self.assertAlmostEqual(budget(8)['mean_error_bound_m'], 4*budget(16)['mean_error_bound_m'])
        with self.assertRaises(ValueError):
            interpolation_budget(times_s=[0,1], window_s=[0,1], frequencies_Hz=[1],
                                 amplitude_bounds_m=[-1])
