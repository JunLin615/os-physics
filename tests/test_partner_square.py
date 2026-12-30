import unittest

import numpy as np

from benchmarks.shoe_partner_square import CAP, L, YIELD, strip, study


class Square(unittest.TestCase):
    def test_outgoing_moments(self):
        d, a = .002, YIELD
        load = strip(d, 0., d, False, True)
        work = CAP*L*(d-a)*(L-(d+a)/2)
        np.testing.assert_allclose(load.sum(axis=1), work, rtol=1e-13)
        np.testing.assert_allclose(load @ [0., 0., L, L], work*L/2, rtol=1e-13)
        # Integrate y and y-u over u<y<L, a<u<d.
        first = CAP*L/2*(L**2*(d-a)-(d**3-a**3)/3)
        second = CAP*L/6*((L-a)**3-(L-d)**3)
        np.testing.assert_allclose(load @ [0., L, 0., L], [first, second], rtol=1e-13)

    def test_return_triangle(self):
        for d in (.5*YIELD, 1.5*YIELD, 2*YIELD, .002, L):
            reverse = max(0., d-2*YIELD)
            for reset in (True, False):
                edge = max(0., d-YIELD) if reset else reverse
                work = CAP*L*((L-d)*reverse+edge**2/2)
                load = strip(d, 0., d, True, reset)
                np.testing.assert_allclose(load.sum(axis=1), work, rtol=1e-13)
                self.assertGreaterEqual(load.min(), 0.)

    def test_balance_and_partition(self):
        a = study(bins=1)
        b = study(bins=3)
        for law in a["cases"]:
            coarse = a["cases"][law]["history"]
            fine = b["cases"][law]["history"]
            self.assertLess(max(v["residual_J"] for v in fine), 1e-16)
            for i, row in enumerate(coarse):
                values = [v["source_J"] for v in fine[3*i:3*i+3]]
                np.testing.assert_allclose(np.sum(values, axis=0), row["source_J"], atol=1e-16)
        for args in (dict(distance=0.), dict(distance=1.), dict(share=2.), dict(bins=True)):
            with self.assertRaises(ValueError):
                study(**args)
