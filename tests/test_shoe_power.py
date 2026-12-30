import unittest

import numpy as np

from benchmarks.shoe_power import compare, sensor


class Power(unittest.TestCase):
    def test_falling(self):
        # y' + y = 1-t, y(0) = 0 gives y = 2-t-2 exp(-t).
        row = sensor([0., 1.], [[1., 0.]], 1., 1.)
        self.assertAlmostEqual(row["peak_s"], np.log(2))
        self.assertAlmostEqual(row["peak_K"], 1-np.log(2))
        self.assertAlmostEqual(row["rise_K"][0], 1-2/np.e)

    def test_adiabatic(self):
        row = sensor([0., 1., 3.], [[1., 0.], [3., 2.]], 2., 0.)
        self.assertAlmostEqual(row["peak_K"], 2.75)
        self.assertAlmostEqual(row["peak_s"], 3.)
        with self.assertRaises(ValueError):
            sensor([0., 1.], [[1., -1.]], 1., 1.)

    def test_power(self):
        row = compare()
        t = 0.
        for part in row["mechanics"]["intervals"]:
            dt = part["end_s"]-t
            energy = dt*(np.array(part["start_W"])+part["end_W"])/2
            np.testing.assert_allclose(energy, part["patch_J"], atol=1e-19)
            t = part["end_s"]
        a, b = row["event"], row["averaged"]
        self.assertAlmostEqual(a["input_J"], b["input_J"], delta=1e-18)
        self.assertGreater(a["peak_K"], 3*b["peak_K"])
        self.assertLess(a["rise_K"][-1], .02*b["rise_K"][-1])
