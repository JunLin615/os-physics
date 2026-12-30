import math
import unittest

from benchmarks.release_resistance import split as half_space
from benchmarks.release_slab import split


class ReleaseSlab(unittest.TestCase):
    def test_storage_by_eigenfunctions(self):
        # Identical slabs share the ramp equally. Project the heat remaining
        # from each impulse onto insulated/fixed cosine modes, then integrate.
        layer = (1., 1e6, 1e-4, 0., "fixed")
        t = .001

        def mode(n):
            wave = math.pi*(n+.5)
            a = .1*wave**2
            return (-1)**n*2*(1-(1+a)*math.exp(-a))/(wave*a*a)

        stored = math.fsum(map(mode, range(500)))
        self.assertAlmostEqual(.5-split(layer, layer, t, rear_loss=True), stored, delta=1e-12)

    def test_thick_limit(self):
        for rear in ("fixed", "insulated"):
            a = (9., 1e6, .001, 3e-5, rear)
            b = (1., 1e6, .001, 1e-5, rear)
            ref = half_space(3000., 1000., a[3], b[3], .001)
            self.assertAlmostEqual(split(a, b, .001), ref["shares"][0], delta=1e-13)

    def test_boundary_sensitivity(self):
        for rear in ("fixed", "insulated"):
            a = (9., 1e6, .0001, 3e-5, rear)
            b = (1., 1e6, .0001, 1e-5, rear)
            incoming = split(a, b, .001)
            self.assertGreater(incoming, .5)
            stored_a = incoming-split(a, b, .001, rear_loss=True)
            stored_b = 1-incoming-split(b, a, .001, rear_loss=True)
            self.assertEqual(stored_a > stored_b, rear == "insulated")
