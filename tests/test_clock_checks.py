import unittest
from fractions import Fraction as F

from benchmarks.fin_memory import checked_clock, clock_box
from os_physics import solve


def example(scale=(1, 1), rate=0.1):
    return dict(
        kind="clock_checks",
        source="synthetic",
        scale=list(scale),
        rate=rate,
        runs=dict(
            first=dict(end_s=4, checks_s=[[4, 4, 4]]),
            second=dict(end_s=2, checks_s=[[2, 2, 2]]),
        ),
    )


class ClockChecks(unittest.TestCase):
    def test_tent(self):
        result = solve(example())
        self.assertEqual(result["radius_s"], "1/5")
        self.assertEqual(
            result["extrema"]["first"]["lower"],
            dict(scale="1", nominal_s="2", residual_s="-1/5"),
        )

    def test_unknown_scale(self):
        result = solve(example((0.5, 1.5)))
        self.assertEqual(result["scale"], ["9/10", "11/10"])
        self.assertEqual(result["radius_s"], "2/5")
        self.assertEqual(result["extrema"]["first"]["upper"]["nominal_s"], "4")

    def test_runs_disagree(self):
        case = example((0.5, 1.5), 0)
        self.assertEqual(solve(case)["radius_s"], "0")
        case["runs"]["second"]["checks_s"] = [[2, 2.1, 2.2]]
        self.assertFalse(solve(case)["feasible"])

    def test_nonadjacent(self):
        case = example()
        case["runs"]["first"]["checks_s"] = [[1, 1, 1], [2, 1, 3], [3, 3.3, 3.3]]
        self.assertFalse(solve(case)["feasible"])

    def test_tail(self):
        case = example()
        case["runs"]["first"]["checks_s"] = [[1, 0.95, 1]]
        result = solve(case)
        self.assertEqual(F(result["radius_s"]), F(7, 20))
        case["runs"]["first"]["checks_s"] = []
        self.assertEqual(solve(case)["radius_s"], "2/5")

    def test_invalid(self):
        for row in ([1, 1, 0], [0, 0, 0], [5, 5, 5], [True, 1, 1]):
            case = example()
            case["runs"]["first"]["checks_s"] = [row]
            with self.assertRaises(ValueError):
                solve(case)
        with self.assertRaises(ValueError):
            solve(example(rate=1))

    def test_projection(self):
        options = dict(
            averaged_slew=True, kernel_skew=True, near_K=0.1, skew_s=0.05, slew=2
        )
        runs = [([0, 4], [], []), ([0, 2], [], [])]
        moved, scale, _ = checked_clock(example(), runs, options)
        args, rate = clock_box(moved, scale, 0.01)
        self.assertEqual(rate, 0.01)
        self.assertEqual(args["near_K"], 0.5)
        self.assertEqual(args["skew_s"], 0.25)
        self.assertEqual(args["far_K"], 0.0025)
        self.assertEqual(options["near_K"], 0.1)
        with self.assertRaises(ValueError):
            checked_clock(example(), runs[::-1], options)
        with self.assertRaises(ValueError):
            checked_clock(example(), runs, dict(options, kernel_skew=False))
