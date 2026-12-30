import cmath
import math
import unittest

from benchmarks.release_images import response


class Images(unittest.TestCase):
    def test_modes(self):
        # Integrate the decaying cosine eigenmodes independently in lag time.
        angle = math.tau*25
        wave = math.tau/.001
        for rear in ("fixed", "insulated"):
            def mode(n):
                kz = (n+(.5 if rear == "fixed" else 0))*math.pi/1e-5
                p = (wave**2+kz*kz)*1e-9+1j*angle
                weight = 1 if not kz else 2
                return weight*(1-(1+p)*cmath.exp(-p))/(10*p*p)

            ref = sum(mode(n) for n in range(1000))
            for n in (8, 24):
                row = response((1., 1e6, 1e-5, rear), .001, wave, 25., n)
                actual = complex(row["cosine"], row["sine"])
                self.assertLess(abs(actual-ref), row["tail"]+1e-13)
            self.assertEqual(row["sine"] > 0, rear == "insulated")

    def test_sign_and_underflow(self):
        row = response((1., 1e6, .01, "fixed"), .001, math.tau/.001, -25., 0)
        self.assertIsNone(row["tail"])
        self.assertLess(row["log_tail"], -90000)
        self.assertAlmostEqual(row["cosine"], -5.35681006339e-6, delta=1e-14)
        self.assertLess(row["sine"], 0.)
