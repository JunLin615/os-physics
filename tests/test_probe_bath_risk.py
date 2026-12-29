import unittest

from benchmarks.probe_bath_risk import budget


class BathRisk(unittest.TestCase):
    def test_crossover(self):
        _, ideal = budget(0.)
        _, tied = budget(ideal["crossover_K"])
        _, noisy = budget(.5)
        self.assertLess(ideal["warm_std_K"], ideal["coast_std_K"])
        self.assertAlmostEqual(tied["warm_std_K"], tied["coast_std_K"], places=8)
        self.assertGreater(noisy["warm_std_K"], noisy["coast_std_K"])

    def test_invalid(self):
        with self.assertRaises(ValueError):
            budget(-.1)
