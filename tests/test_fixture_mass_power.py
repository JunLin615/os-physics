import unittest

import numpy as np

from benchmarks.fixture_mass_active import exposure
from benchmarks.fixture_mass_power import integrate
from benchmarks.fixture_mass_tube import controls
from benchmarks.fixture_transfer import SIZE


class StoredPower(unittest.TestCase):
    def setUp(self):
        self.x = np.tile(np.linspace(0., 1., 5), (3, 1))
        self.basis = controls(self.x.shape, local=True)
        self.scale = 1.e12*SIZE[0]*SIZE[1]/10

    def field(self, values):
        return (self.basis @ values.ravel()).reshape(-1, 3, 3)

    def test_closed_polynomial(self):
        p = self.field(1.+self.x**2)
        v = self.field(1.-2*self.x**2)
        out = integrate([p, p], [v, v], 0)/self.scale
        for limits, value in zip(out, (4/3, .5*(1+2/3+1/5), 1/3, 1-1/3-2/5)):
            np.testing.assert_allclose(limits, value)

    def test_moving_cut(self):
        p = self.field(self.x-.31)
        v = self.field(self.x-.8)
        r, s = .69, -.49
        exact = [r**2/2, r**3/6, r**2/2+r*s, r**3/3+r**2*s/2]
        for width in (0., .03):
            out = integrate([p-width, p+width], [v-width, v+width], 5)/self.scale
            for (a, b), value in zip(out, exact):
                self.assertLess(a, value)
                self.assertGreater(b, value)

    def test_touching_right_derivative(self):
        p = self.field(0.*self.x)
        v = self.field(self.x-.2)
        out = integrate([p, p], [v, v], 1)/self.scale
        self.assertLessEqual(out[2, 0], .32)
        self.assertGreaterEqual(out[2, 1], .32)
        np.testing.assert_array_equal(out[[0, 1, 3]], 0.)

    def test_energy_difference_and_work(self):
        # p=1+t and v=1 over a gate inside one polynomial piece.
        history = [(0., 1., None, None, (0., 0., 0., 0.))]
        u = np.tile(np.linspace(0., 1., 8), (self.x.size, 1))
        zero = np.zeros_like(u)
        block = self.field(1.+0.*self.x)
        out = exposure(history, (.25, .75), ([u], [zero]), ([1.+zero], [zero]), self.basis,
                       block, np.ones(len(block)), 2)
        for name in ("baseline", "damped"):
            row = out[name]
            np.testing.assert_allclose(row["force_change_N"], .5*self.scale)
            np.testing.assert_allclose(row["integrated_rate_N"], .5*self.scale)
            np.testing.assert_allclose(row["stored_change_J"], .75*self.scale)
            lo, hi = row["integrated_power_J"]
            self.assertLess(lo, .75*self.scale)
            self.assertGreater(hi, .75*self.scale)

    def test_paired_crossing(self):
        from benchmarks.fixture_mass_power import paired

        p = self.field(self.x-.4)
        for shift in (-.1, .1):
            change = self.field(np.full_like(self.x, shift))
            out = paired([p, p], [change, change], 4)/self.scale
            force = ((.6+shift)**2-.6**2)/2
            energy = ((.6+shift)**3-.6**3)/6
            for (lo, hi), exact in zip(out, (force, energy)):
                self.assertLess(lo, exact)
                self.assertGreater(hi, exact)

    def test_common_error_does_not_obscure_difference(self):
        # Constant active displacement, positive linear increment. A
        # shared baseline error exceeds the entire change.
        history = [(0., 1., None, None, (.2, .1, .001, .01))]
        du = np.tile(np.linspace(.05, .1, 8), (self.x.size, 1))
        zero = np.zeros_like(du)
        block = self.field(1.+0.*self.x)
        out = exposure(history, (0., 1.), ([zero], [du]), ([zero], [zero+.05]), self.basis,
                       block, np.ones(len(block)), 2)
        pair = out["damped_minus_baseline"]
        lo, hi = pair["force_change_N"]
        np.testing.assert_allclose([lo, hi], np.array([.048, .052])*self.scale)
        self.assertLess(out["damped"]["force_change_N"][0], 0.)
        for key, value in (("mean_compression_N", .075), ("mean_stored_J", .075+.0175/6),
                           ("stored_change_J", .05+.5*(.1**2-.05**2))):
            a, b = pair[key]
            self.assertLess(a, value*self.scale)
            self.assertGreater(b, value*self.scale)
