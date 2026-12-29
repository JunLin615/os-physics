import unittest

import numpy as np

from benchmarks.tank_windows import study, witness


class OrderedWindows(unittest.TestCase):
    def test_exact_gap(self):
        # Two adjacent unit pulses must fit entirely in gaps at zero tolerance.
        signal = [0.,1.,1.,0.]
        self.assertIsNone(witness(signal, 1., 0., 0., 1.99))
        row = witness(signal, 1., 0., 0., 2.)
        np.testing.assert_allclose(row["shifts_s"], [-1,-1,1,1])
        with self.assertRaises(ValueError):
            witness(signal, 1., 0., 0., -1.)

    def test_hidden_changes(self):
        result = study()
        self.assertFalse(result["unresolved"])
        self.assertEqual(len(result["missed"]), 26)
        self.assertNotIn(32, [r["index"] for r in result["missed"]])
        self.assertAlmostEqual(result["largest_found_J"], 1.56291507)
        for row in result["missed"]:
            for key in ("total", "wall"):
                m = row[key]
                self.assertTrue(np.all(np.diff(m["shifts_s"]) >= -1e-9))
                self.assertLessEqual(max(abs(np.array(m["averages_W"])+m["zero_W"])), .08+1e-9)
