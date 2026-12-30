import math
import unittest

import numpy as np

from benchmarks.shoe_timing_budget import budget, derivative


def state(z):
    return np.array([float(z)]), np.ones((2, 1)), np.array([[1.], [-2.], [3.], [4.], [0.]])


def study(z, time, limits):
    row = dict(source_bin=0, fraction=[0, 1], shoe_J=.25, platen_J=.75)
    pulse = dict(step=0, steps=1, step_s=2, offset_s=time*2, direction=dict(time=limits))
    return budget([[state(z)]], [row], [pulse])


class Timing(unittest.TestCase):
    def test_decay(self):
        data = study(-2, .5, [.125, .375])
        self.assertEqual(data["any"]["local_upper_K"][0], [.75, 1.5, 2.25, 3.])
        self.assertEqual(data["nearest"]["local_upper_K"][0][0], .25)
        self.assertEqual(data["any"]["storage_upper_J"], [0])
        for i in range(17):
            t = .125+i/64
            self.assertLessEqual(abs(math.exp(-2*(1-t))-math.exp(-1)), .75)

    def test_zero_and_growth(self):
        for data in (study(-2, .5, [.5, .5]), study(0, .5, [0, 1])):
            self.assertFalse(any(data["any"]["local_upper_K"][0]))
        self.assertEqual(derivative(state(.5))[0, 0], 1)
        with self.assertRaises(ValueError):
            derivative(state(1))
        with self.assertRaises(ValueError):
            study(0, .5, [0, 1.01])
