from unittest import TestCase

from benchmarks.hot_space import assembly, reference
from benchmarks.hot_transient import exact
from os_physics import solve


class AxialDiffusion(TestCase):
    def test_lumped(self):
        self.assertAlmostEqual(reference(1),exact(12,10)["compression_N"],places=4)
        with self.assertRaisesRegex(ArithmeticError,"ambiguous"):
            reference(1,steps=1)

    def test_separation(self):
        coarse = solve(assembly(2,2,duration=2.))
        self.assertAlmostEqual(coarse["intervals"][-1]["stop_feedback"]["compression_N"],
                               reference(2,duration=2.,steps=2),places=7)
        self.assertGreater(reference(1)-reference(8),170)
        self.assertLess(reference(16)-reference(32),1.)
        self.assertGreater(reference(32,steps=16)-reference(32),25)
