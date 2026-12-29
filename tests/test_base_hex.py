from importlib.util import find_spec
import unittest

import numpy as np

from benchmarks.base_hex import _precise, assemble, study
from benchmarks.base_sync import _propagate


class Residues(unittest.TestCase):
    def test_reversals(self):
        times = np.array([0., .01, .03])
        samples = np.array([.005, .019])
        args = (np.array([9., 1000.]), np.array([1., -.2]),
                np.array([[0., 0.], [1., .5], [-2., .3]]), times, samples, 10., .02)
        values, _ = _propagate(*args, True)
        self.assertAlmostEqual(_precise(*args), values[0]-values[1], delta=1e-18)

    def test_coincident_poles(self):
        with self.assertRaises(ValueError):
            _precise([25.], [1.], np.array([[0.], [1.]]), [0., .1], [.01, .02], 10., .02)


@unittest.skipUnless(find_spec("skfem"), "optional scikit-fem")
class Brick(unittest.TestCase):
    def test_mass_and_chord(self):
        mass, k, load, weights, area = assemble(1)
        self.assertAlmostEqual(area, .01)
        self.assertAlmostEqual(weights.sum(), 5.)
        # The omitted Q2 clamp functions integrate to 1/6 of one cell.
        np.testing.assert_allclose(load.sum(axis=0), 2.4*(1-1/12))
        self.assertEqual(k.shape, (108, 108))
        self.assertAlmostEqual(mass.sum(), 3*2.4*(1-(2/6-2/15)/2))

    def test_clock(self):
        data = study(1, precision_check=True)
        self.assertTrue(data["first_decreasing"])
        self.assertAlmostEqual(data["maximum"]["witness_rad"]*1e6, 46.57042, places=5)
        self.assertLess(data["time_bound_rad"], 2.1e-14)
        for key in ("minimum", "maximum"):
            row = data[key]
            self.assertLess(abs(row["modal_minus_residue_rad"]), 1e-16)
            lo, hi = row["time_adjusted_rad"]
            self.assertLess(lo, row["residue_rad"])
            self.assertGreater(hi, row["residue_rad"])
