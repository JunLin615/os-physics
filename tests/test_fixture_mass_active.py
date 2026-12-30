import unittest

import numpy as np
from scipy.sparse import eye

from benchmarks.fixture_mass_active import exposure, intersection, ranges
from benchmarks.fixture_mass_coupled import joint
from benchmarks.fixture_mass_tube import check, coefficients, controls
from benchmarks.fixture_transfer import SIZE


class ActiveShoe(unittest.TestCase):
    def setUp(self):
        self.x, self.y = np.meshgrid(np.linspace(0., 1., 5), np.linspace(0., 1., 3))
        self.area = SIZE[0]*SIZE[1]/10
        self.basis = controls(self.x.shape, local=True)

    def field(self, x):
        return (self.basis @ x.ravel()).reshape(-1, 3, 3)

    def test_intersection(self):
        first = self.field(self.x-.24)
        second = self.field(self.y-.69)
        expected = .76*.31*self.area
        lo, hi = intersection(first, second, 6)
        self.assertLessEqual(lo, expected)
        self.assertGreaterEqual(hi, expected)
        self.assertLess(hi-lo, .0001*self.area)
        np.testing.assert_array_equal(intersection(first, first*0, 2), [0., 0.])
        upper = intersection(first, -first, 6)[1]
        self.assertLess(upper, self.area*.002)

    def test_gate_uses_paired_histories(self):
        history = [(0., .5, None, None, (0., 0., 0., 0.)), (.5, 1., None, None, (0., .1, 0., .2))]
        block = self.field(self.x-.5)
        gain = np.ones(len(block))
        zero = np.zeros((self.x.size, 8))
        one = np.ones_like(zero)
        velocities = ([zero, one], [zero, -2*one])
        out = exposure(history, (.5, 1.), ([zero, zero], [zero, .25*one]), velocities,
                       self.basis, block, gain, 4)
        self.assertEqual(out["pieces"], 1)
        np.testing.assert_allclose(out["baseline"]["mean_advancing_m2"], .5*self.area)
        np.testing.assert_allclose(out["damped"]["mean_active_m2"], .75*self.area)
        np.testing.assert_allclose(out["damped"]["mean_advancing_m2"], 0.)
        np.testing.assert_allclose(out["damped"]["velocity_m_s"], [-1.3, -.7])

    def test_speed_in_physical_seconds(self):
        # Unit mass, linearly increasing force reaching one N in 2 s.
        # At one second the undamped velocity must be .25 m/s.
        seen = []
        def collect(nodes, v):
            seen.append(coefficients(nodes, v)[0, -1])
        joint(eye(1), 0.*eye(1), 0.*eye(1), np.ones(1), {"u": np.ones(1)},
              2., (.5, 1.), .1, 1.e-9, velocities=(collect, None))
        self.assertAlmostEqual(seen[-1], .25)
        with self.assertRaises(ValueError):
            check(contact_history=True)

    def test_space_time_hull(self):
        nodes = np.polynomial.legendre.leggauss(9)[0]
        data = (1.-(nodes-.1)**2)*(1.-(self.x.ravel()[:, None]-.16)**2)
        lo, hi = ranges(self.basis, coefficients(nodes, data), np.full(len(self.basis), .2))
        self.assertGreater(hi.max(), 1.2)
        self.assertLess(lo.min(), data.min()-.2)
