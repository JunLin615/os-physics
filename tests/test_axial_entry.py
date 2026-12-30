import unittest
import numpy as np

from benchmarks.axial_defect import BETA, H, classify, incoming, study


class Entry(unittest.TestCase):
    def test_known_touch(self):
        # At 40 N on the centre the edge is just at the translated support.
        force = np.array([0.0, 40.0, 0.0])
        rise = np.array([0.0, (2000 + H[1, 1] * 40) / 400, 5.25])
        saved = (300 + rise) * np.exp(-BETA * force) - 300
        u = np.tile(saved[None, :, None], (4, 1, 3))
        f = np.tile(force, (4, 1))
        bath = np.array([290.0, 300 + rise[1], 320.0])
        state, speed = incoming(u, f, bath, 2000.0, 1e-10)
        self.assertEqual(state, "uncertain")
        # Centre flux is zero. Right pressure is zero.
        self.assertAlmostEqual(
            speed, 400 / 20000 * 14.75 / (1 / 4000 + 0.02 / 3 / 20), delta=1e-6
        )
        bath[2] = 290.0
        self.assertLess(incoming(u, f, bath, 2000.0, 1e-10)[1], 0.0)
        self.assertIsNone(incoming(u, f, bath, 2000.0, 1.0)[1])

    def test_unresolved_not_unique(self):
        rows = [
            dict(state="open", start_s=0.0),
            dict(state="uncertain", start_s=1.0, at_zero_lower_nm_s=-1.0),
            dict(state="loaded", start_s=2.0),
        ]
        result = classify(rows)
        self.assertEqual(result["first_right_bracket_s"], [1.0, 2.0])
        self.assertFalse(result["unique_entry_on_checked_prefix"])
        self.assertIsNone(classify(rows[:2])["first_right_bracket_s"])
        rows[1]["at_zero_lower_nm_s"] = 1.0
        self.assertTrue(classify(rows)["unique_entry_on_checked_prefix"])

    def test_cycle(self):
        row = study(cells=4, rtol=1e-7, limit=0.01, resolution=0.0001)
        a, b = row["first_right_bracket_s"]
        self.assertTrue(7.0 < a < 7.228 and 7.227 < b < 7.5)
        self.assertTrue(row["unique_entry_on_checked_prefix"])
