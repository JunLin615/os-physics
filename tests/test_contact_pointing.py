import unittest

from benchmarks.contact_pointing import OPEN_S, audit, cooling, exact_K
from os_physics import solve


class ContactPointing(unittest.TestCase):
    def test_release(self):
        self.assertAlmostEqual(exact_K(OPEN_S), 305.)
        self.assertAlmostEqual(exact_K(0), 310.)
        coarse, fine = [audit(solve(cooling(n))) for n in (8, 16)]
        self.assertEqual(coarse["computed_open_interval_s"], [8., 10.])
        self.assertEqual(fine["computed_open_interval_s"], [8., 9.])
        for a, b in zip(coarse["samples"], fine["samples"], strict=True):
            self.assertLess(a["time_rad"], b["time_rad"])
            self.assertLess(b["time_rad"], 0.)
            self.assertLess(abs(b["coupling_rad"]), 1e-12)
            self.assertLess(abs(b["equilibrium_rad"]), 1e-12)
        self.assertEqual(len(fine["samples"]), 4)
        before, after = fine["samples"][1:3]
        self.assertGreater(before["temperature_error_K"], after["temperature_error_K"])
        self.assertLess(abs(before["time_rad"]), abs(after["time_rad"]))
