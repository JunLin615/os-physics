import unittest

import mpmath as mp

from benchmarks.release_resistance import split


class Resistance(unittest.TestCase):
    def test_time_response(self):
        # Independent inversion of the two Laplace branch impedances.
        for falling in (False, True):
            with mp.workdps(35):
                duration = mp.mpf('.001')

                def energy(s):
                    a = mp.mpf('.00003')+1/(3000*mp.sqrt(s))
                    b = mp.mpf('.00001')+1/(1000*mp.sqrt(s))
                    source = 2*(1-1/(duration*s)) if falling else 1
                    return b/(a+b)*source/(duration*s*s)

                reference = float(mp.invertlaplace(energy, duration, method='talbot'))
            a, b = split(3000., 1000., 3e-5, 1e-5, .001, falling=falling)["shares"]
            self.assertAlmostEqual(a, reference, delta=1e-13)
            self.assertAlmostEqual(a+b, 1., delta=1e-14)

    def test_limits(self):
        self.assertEqual(split(3., 1., 0., 0., 1.)["shares"], [.75, .25])
        self.assertGreater(split(1., 1., 1., 0., 1e-40)["shares"][0], 0.)
        with self.assertRaises(ValueError):
            split(1., 1., -1., 0., 1.)
