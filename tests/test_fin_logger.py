import unittest

import numpy as np

from benchmarks.fin_logger import compare, counter_ticks, ideal_timer


class LoggerClock(unittest.TestCase):
    def test_serial_digits(self):
        expected = np.arange(4211)*20
        for start in (1917, 2739, 3558):
            expected[start:] += 1
        np.testing.assert_array_equal(counter_ticks(4211), expected)
        expected[7] += 1
        row = compare(expected/100)
        self.assertEqual(row["mismatches"], [7])
        self.assertEqual(row["max_label_difference_s"], .03)
        self.assertEqual(row["ideal_2_5_Hz"]["sampled_peak"], 0.)
        self.assertGreater(row["printed_2_5_Hz"]["sampled_peak"], .2)

    def test_readings_preserved(self):
        t = np.array([0., .2, .41])
        (clock, a, b), = ideal_timer([(t, t, t)])
        np.testing.assert_array_equal(clock, [0., .2, .4])
        self.assertIs(a, t)
        self.assertIs(b, t)
        with self.assertRaises(ValueError):
            compare(np.array([.005]))
        with self.assertRaises(ValueError):
            counter_ticks(0)
