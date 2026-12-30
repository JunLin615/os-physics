import unittest

from benchmarks.fixture_live import study, transient


class Retry(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.run_data = study("P1", trilinear=True, depth=0, include_temperature=True)

    def solve(self, limit, snapshots):
        return transient(self.run_data, 1, 6e-6, density=2700., heat_depth=4,
                         heat_space_order=4, local_heat=True, front_depth=2,
                         max_front_depth=limit, snapshots=snapshots)

    def test_total_inside_local_outside(self):
        history = []
        result = self.solve(2, history)
        self.assertEqual(result["unresolved"], "front depth exhausted")
        self.assertEqual(len(history), 1)
        self.assertEqual(len(result["history"]), 1)
        check, = result["front_checks"]
        self.assertTrue(check["total_inside"])
        self.assertEqual(check["outside_ids"], [21])
        self.assertNotIn("moving_heat_J", result)

    def test_retry(self):
        history = []
        result = self.solve(4, history)
        self.assertNotIn("unresolved", result)
        self.assertEqual(len(history), 2)
        first, last = result["front_checks"]
        self.assertGreater(last["iteration"], first["iteration"])
        self.assertNotEqual(first["moving_heat_J"], last["moving_heat_J"])
        self.assertEqual(last["moving_heat_J"], result["moving_heat_J"])
        step = result["history"][1]
        self.assertEqual(step["accepted_front_depth"], 3)
        self.assertEqual(step["shoe_heat"]["moving_outside_ids"], [])

    def test_requires_local(self):
        with self.assertRaisesRegex(ValueError, "local"):
            transient(self.run_data, 1, max_front_depth=2)
