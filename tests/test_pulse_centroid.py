import json
import unittest

import mpmath

from benchmarks.pulse_projection import consistent, partial, solve
from os_physics.pulse_reference import mode_history


class Centroid(unittest.TestCase):
    def test_hinge_kernel(self):
        segment = dict(duration_s=1, conductance_W_K=[[0]], offsets_s=[.5],
                       impulses_J=[[1]], support_s=[[0, 1]], max_rate_per_s=[2])
        spec = dict(terms=[dict(weights=[1])], windows_s=[[0, .5]])
        row, = mode_history([[1]], [0], [segment], spec)
        # E[(.5-X)+] at fixed mean .5. The middle and outer halves attain
        # the exact extrema, even though the window cuts through the pulse.
        lo, hi = row["window_J_s"]["joint"]
        self.assertTrue(.06249 < lo <= .0625)
        self.assertTrue(.1875 <= hi < .18751)
        segment["max_rate_per_s"] = [1]
        row, = mode_history([[1]], [0], [segment], spec)
        lo, hi = row["window_J_s"]["joint"]
        self.assertTrue(lo <= .125 <= hi)
        self.assertLess(hi-lo, 1e-5)

    def test_original_windows(self):
        for coupled in (False, True):
            data = partial(coupled=coupled)
            box = solve(data)["mode_references"]["difference"][-1]["window_J_s"]
            lo, hi = box["joint"]
            a, b = box["panel_joint"]
            self.assertGreater(lo-a, .006)
            self.assertGreater(b-hi, .008)

    def test_consistent_capacity(self):
        ctx = mpmath.mp.clone()
        ctx.dps = 70
        data = consistent()
        rows = solve(data)["mode_references"]["difference"]
        json.dumps(rows, allow_nan=False)
        spec = data["mode_references"]["difference"]
        C = ctx.matrix(data["capacity_J_K"])
        # Propagate nodal energies C*T directly. Their generator is -K*C^-1.
        for spans in ([(0, 1, 1)], [(.25, .75, 2)], [(0, .25, 2), (.75, 1, 2)]):
            states = [ctx.matrix([0, 0, 0, 1]) for _ in range(2)]
            for i, segment in enumerate(data["segments"]):
                a, b = spec["windows_s"][i]
                cuts = sorted({a, b, 0, segment["duration_s"]} |
                              {x for u, v, r in spans for x in (u, v)})
                actual = ctx.matrix(segment["conductance_W_K"])*C**-1
                trial = ctx.diag([1+i, 2-i])
                for j, A in enumerate((actual, trial)):
                    for x, y in zip(cuts, cuts[1:]):
                        q = sum(r for u, v, r in spans if u <= x and y <= v)
                        g = (-1)**i if a <= x and y <= b else 0
                        M = ctx.matrix([[-A[0, 0], -A[0, 1], 0, q],
                                        [-A[1, 0], -A[1, 1], 0, q],
                                        [g, g, 0, 0], [0, 0, 0, 0]])
                        states[j] = ctx.expm(M*(y-x))*states[j]
                box = rows[i]["window_J_s"]
                self.assertLessEqual(abs(states[0][2]-states[1][2]), box["residual_upper"])
                lo, hi = box["joint"]
                self.assertTrue(lo <= states[0][2] <= hi)
