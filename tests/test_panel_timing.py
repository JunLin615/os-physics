import json
from pathlib import Path
import unittest

from os_physics.panel_jump import solve


def example():
    data = json.loads((Path(__file__).parents[1]/"studies/panel_jump.json").read_text())
    return dict(data, monotone_bins=True)


class Timing(unittest.TestCase):
    def test_bins(self):
        data = example()
        result = solve(**data)
        self.assertEqual(len(result["bins"]), 12)
        interval = result["timing"]
        self.assertGreater(interval["lower"], .01)
        self.assertLess(interval["upper"], .011)
        self.assertLess(interval["lower"], interval["upper"])
        data["shared_time"] = True
        self.assertEqual(len(solve(**data)["bins"]), 6)

    def test_interior_sample(self):
        # Endpoint tests miss a feasible switch inside the interval.
        data = dict(source="synthetic", times_s=[1, 5, 11], jump_s=[1, 5],
                    relative=.5, allowance_K=0, shared_time=True, monotone_bins=True,
                    models=dict(a=dict(step_K=[1, 6, 15], delayed_K=[[0, 6, 11], [0, 0, 7]],
                                       bias_K=[0, 0]),
                                b=dict(step_K=[1, 5, 15], delayed_K=[[0, 4, 7], [0, 0, 5]],
                                       bias_K=[0, 0])))
        coarse = solve(**data)["timing"]
        self.assertIsNone(coarse["upper"])
        self.assertFalse(coarse["separate"])
        data["jump_s"].insert(1, 3)
        data["models"]["a"]["delayed_K"].insert(1, [0, 3, 8])
        data["models"]["b"]["delayed_K"].insert(1, [0, 4, 6])
        fine = solve(**data)["timing"]
        self.assertLessEqual(coarse["lower"], fine["upper"])
        self.assertAlmostEqual(fine["upper"], 2/7)

    def test_separate_and_invalid(self):
        data = example()
        result = solve(**dict(data, relative=0))
        self.assertTrue(result["timing"]["separate"])
        model = next(iter(data["models"].values()))
        model["delayed_K"][0][0] = -1
        with self.assertRaises(ValueError):
            solve(**data)
