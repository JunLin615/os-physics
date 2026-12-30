import unittest

import numpy as np
from scipy.integrate import quad

from benchmarks.shoe_partner_normal import modes, response, study
from benchmarks.shoe_partner_square import L, YIELD


class Normal(unittest.TestCase):
    def test_uniform(self):
        t = .001
        load = L**2/6*np.array([2., 1., 1., 2.])
        for lateral in (True, False):
            for consistent in (True, False):
                rates, V = modes(lateral, consistent)
                r = response(t, np.tile(rates, 2))
                # Uniform 1 W/m² step on an insulated sheet and half space.
                for h, target in [(r[:4], 2*np.sqrt(t/(np.pi*1e7))), (r[4:], t/1000.)]:
                    np.testing.assert_allclose((V*h) @ V.T @ load, target, rtol=1e-13, atol=0.)

    def test_kernel_by_quadrature(self):
        rates = np.array([0., .5, 20., 1e4])
        t = .001
        values = response(t, np.tile(rates, 2))
        for j, rate in enumerate(rates):
            # Integrate the singular kernel with lag = z².
            ref = 2*quad(lambda z: np.exp(-rate*z*z), 0., np.sqrt(t))[0]/np.sqrt(np.pi*1e7)
            self.assertAlmostEqual(values[j], ref, delta=1e-18)
            ref = quad(lambda z: np.exp(-rate*z), 0., t)[0]/1000.
            self.assertAlmostEqual(values[4+j], ref, delta=1e-19)

    def test_fixed_footprint(self):
        def result(**kw):
            row = study(bins=32, **kw)["reset_minus_carried"]
            self.assertAlmostEqual(row["work_J"], 7.9988e-7, delta=1e-19)
            self.assertLess(row["exchange_defect_J"], 1e-20)
            return row["shoe_out_J"]
        base = result()
        self.assertLess(abs(result(lateral=False)-base), 1e-12)
        self.assertGreater(base-result(consistent=True), 4e-9)
        self.assertEqual(study(bins=2, distance=YIELD/2)["reset_minus_carried"]["work_J"], 0.)
        for bad in (dict(distance=0.), dict(bins=True), dict(share=2.), dict(lateral="no")):
            with self.assertRaises(ValueError):
                study(**bad)
