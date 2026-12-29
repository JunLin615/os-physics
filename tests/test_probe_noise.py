import unittest
import numpy as np
from scipy.integrate import quad
from scipy.stats import chi2

from os_physics.probe_resets import noise_coverage


class Noise(unittest.TestCase):
    def test_polar(self):
        # Two independent pairs give weights 1 and 4.
        report = noise_coverage(np.eye(4), np.diag([1,1,4,4]), [2])
        cutoff = chi2.ppf(.95, 2)
        def radial(x):
            return 1-np.exp(-cutoff/(2*(1+3*np.sin(x)**2)))
        exact = quad(radial, 0, np.pi/2)[0]*2/np.pi
        self.assertAlmostEqual(report["lower"], exact, places=9)
        self.assertAlmostEqual(report["upper"], exact, places=9)
        self.assertEqual(report["status"], "ok")

    def test_epoch_common_mode(self):
        actual = np.eye(5)+3*np.ones((5,5))
        report = noise_coverage(np.eye(5), actual, [2,4])
        self.assertAlmostEqual(report["lower"], .95)
        self.assertEqual(noise_coverage(np.eye(5), actual, [1,2,3,4])["status"], "no_contrasts")

    def test_budget(self):
        report = noise_coverage(np.eye(4), np.diag([1,1,4,4]), [2], max_terms=1)
        self.assertEqual(report["status"], "unresolved")
        self.assertAlmostEqual(report["upper"]-report["lower"], .5)
        with self.assertRaises(ValueError):
            noise_coverage(np.eye(4), np.zeros((4,4)), [2])
