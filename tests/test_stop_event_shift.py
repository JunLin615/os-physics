from fractions import Fraction as Q
import unittest

from os_physics._pressure_windows import compare_events


class EventShift(unittest.TestCase):
    def test_unique_sign(self):
        events = [dict(sample=0, entering=True, bracket_s=[.6, .65]),
                  dict(sample=0, entering=False, bracket_s=[.7, .72])]
        a, b = compare_events([[[.1, .8]]], events, 0., 1.)
        self.assertEqual((a["timing"], b["timing"]), ("later", "earlier"))
        self.assertLessEqual(Q(a["shift_s"][0]), Q(.6)-Q(.1))
        self.assertGreaterEqual(Q(a["shift_s"][1]), Q(.65)-Q(.1))
        self.assertEqual(b["coupled_event_indices"], [1])

    def test_unmatched(self):
        event = dict(sample=0, entering=True, bracket_s=[.3, .5])
        row, = compare_events([[[.4, 1.]]], [event], 0., 1.)
        self.assertEqual(row["timing"], "unresolved")
        for runs, changes in (([[0., .4], [.4, 1.]], [event]), ([[.4, 1.]], [event, event]),
                              ([[0., 1.]], [event]), ([[.4, 1.]], [])):
            rows = compare_events([runs], changes, 0., 1.)
            self.assertTrue(rows)
            for row in rows:
                self.assertEqual(row["timing"], "unmatched")
                self.assertNotIn("shift_s", row)
