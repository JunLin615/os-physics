import json
from pathlib import Path
import random
import unittest

from os_physics import solve


def brute(period_us, latency_us, clear_us, readings_us):
    def walk(ticks, reads, clears):
        i = len(reads)
        a,b = latency_us[i]
        for delay in range(a,b+1):
            read = ticks[-1]*period_us+delay
            limit = readings_us[i]
            if limit and not limit[0] <= read <= limit[1]:
                continue
            if i == len(clear_us):
                yield (ticks, reads+[read], clears)
            else:
                u,v = clear_us[i]
                for end in range(read+u, read+v+1):
                    yield from walk(ticks+[end//period_us+1], reads+[read], clears+[end])
    return list(walk([0],[],[]))


class Flags(unittest.TestCase):
    def test_exhaustive_small(self):
        rng = random.Random(708)
        def span():
            a = rng.randrange(6)
            return [a,a+rng.randrange(4)]
        for _ in range(150):
            args = dict(period_us=rng.randrange(1,6), latency_us=[span() for i in range(3)],
                        clear_us=[span(),span()], readings_us=[None,None,None])
            if rng.randrange(2):
                a = rng.randrange(20)
                args["readings_us"][rng.randrange(3)] = [a,a+rng.randrange(5)]
            paths = brute(**args)
            result = solve(dict(kind="fin_flag", **args))
            self.assertEqual(result["feasible"], bool(paths))
            if paths:
                for key, extreme in [("earliest",min), ("latest",max)]:
                    trace = tuple(result[key][k] for k in ("ticks","read_us","cleared_us"))
                    self.assertIn(trace, paths)
                    for actual, column in zip(trace, zip(*paths)):
                        self.assertEqual(actual, [extreme(row) for row in zip(*column)])

    def test_independent_time_check(self):
        case = json.loads((Path(__file__).parents[1]/"examples/fin_flag.json").read_text())
        r = solve(case)
        self.assertEqual(r["earliest"]["ticks"], [0,1,3,4])
        self.assertEqual(r["latest"]["ticks"], [0,2,3,4])
        case["readings_us"][1] = [400500,400500]
        self.assertFalse(solve(case)["feasible"])

    def test_tie(self):
        r = solve(dict(kind="fin_flag", period_us=10, latency_us=[[0,0],[0,0]],
                       clear_us=[[10,10]]))
        self.assertEqual(r["earliest"]["lost"], 1)

    def test_invalid(self):
        for delay in ([[0.,1]], [[1,0]], [[0,True]], []):
            with self.assertRaises(ValueError):
                solve(dict(kind="fin_flag", period_us=1, latency_us=delay, clear_us=[]))
