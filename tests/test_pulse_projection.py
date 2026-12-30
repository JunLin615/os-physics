import mpmath
import unittest

from benchmarks.pulse_projection import case
from os_physics import solve
from os_physics.pulse_reference import mode_history


class Projection(unittest.TestCase):
    def test_waveforms(self):
        context = mpmath.mp.clone()
        context.dps = 70
        exp = context.exp
        for leak in (0, 2**-15):
            data = case(leak)
            rows = solve(data)["mode_references"]["difference"]
            for windows in ([(0, 1, 1)], [(.25, .75, 2)], [(0, .25, 2), (.75, 1, 2)]):
                state = [0., 0.]
                window = 0.
                for i, (row, segment) in enumerate(zip(rows, data["segments"], strict=True)):
                    integrals = []
                    for j, old in enumerate(state):
                        k = context.mpf(segment["conductance_W_K"][j][j])
                        state[j] = old*exp(-k)+sum(
                            r*(exp(-k*(1-b))-exp(-k*(1-a)))/k for a, b, r in windows)
                        integrals.append((old+1-state[j])/k)
                    end, area = state[0]-state[1], integrals[0]-integrals[1]
                    window += (-1)**i*area
                    for key, value in (("end_J", end), ("integral_J_s", area), ("window_J_s", window)):
                        box = row[key]
                        a, b = box["joint"]
                        x, y = box["separate"]
                        self.assertTrue(x < a <= value <= b < y, (leak, windows, key, a, value, b))
                        self.assertEqual(box["residual_upper"] > 0, bool(leak))

    def test_zero_rate_and_impulse(self):
        segments = [dict(conductance_W_K=[[0]], duration_s=1, offsets_s=[.25], impulses_J=[[2]])]
        terms = [dict(weights=[1]), dict(weights=[-3])]
        row, = mode_history([[1]], [1], segments, dict(terms=terms, window_gains=[-2]))
        self.assertEqual(row["end_J"]["joint"], [-6, -6])
        self.assertEqual(row["window_J_s"]["joint"], [10, 10])

    def test_validation(self):
        data = case()
        for spec in (dict(terms=[]), dict(terms=[dict(weights=[1, 1])]),
                     dict(terms=[dict(weights=[1, 0])], window_gains=[1])):
            with self.assertRaises(ValueError):
                mode_history(data["capacity_J_K"], data["initial_rise_K"], data["segments"], spec)

    def test_partial_gates(self):
        ctx = mpmath.mp.clone()
        ctx.dps = 70
        gates = [[.125, .625], [.375, .875]]
        for leak in (0, 2**-15):
            data = case(leak)
            data["mode_references"]["difference"]["windows_s"] = gates
            rows = solve(data)["mode_references"]["difference"]
            for spans in ([(0, 1, 1)], [(.25, .75, 2)], [(0, .25, 2), (.75, 1, 2)]):
                state = [0, 0]
                total = 0
                for i, (a, b) in enumerate(gates):
                    for j, old in enumerate(state):
                        k = ctx.mpf(data["segments"][i]["conductance_W_K"][j][j])

                        def at(t):
                            return old*ctx.exp(-k*t)+sum(
                                r*(ctx.exp(-k*(t-min(t,v)))-ctx.exp(-k*(t-u)))/k
                                for u,v,r in spans if t > u)

                        heat = sum(r*max(0, min(b,v)-max(a,u)) for u,v,r in spans)
                        total += (-1)**(i+j)*(heat+at(a)-at(b))/k
                        state[j] = at(1)
                    box = rows[i]["window_J_s"]
                    lo, hi = box["joint"]
                    x, y = box["separate"]
                    self.assertTrue(x < 0 < lo <= total <= hi < y)
                    self.assertEqual(box["residual_upper"] > 0, bool(leak))

    def test_common_residual(self):
        data = case(2**-15)
        spec = data["mode_references"]["difference"]
        spec.update(windows_s=[[.125, .625], [.375, .875]])
        spec["terms"][1] = dict(weights=[-1, 0], rates_per_s=[1, 2])
        row = solve(data)["mode_references"]["difference"][-1]["window_J_s"]
        self.assertEqual(row["residual_upper"], 0)
        self.assertLess(row["separate"][0], 0)
        self.assertLessEqual(row["joint"][0], 0)
        self.assertGreaterEqual(row["joint"][1], 0)

    def test_instantaneous_and_zero_rate(self):
        s = dict(duration_s=1, offsets_s=[.5], impulses_J=[[4]], conductance_W_K=[[0]])
        spec = dict(terms=[dict(weights=[1])], windows_s=[[.25, .75]])
        row, = mode_history([[2]], [1], [s], spec)
        self.assertEqual(row["window_J_s"]["joint"], [2, 2])
        for gates in ([], [[0]], [[.5, .5]], [[0, 1.5]]):
            with self.assertRaises(ValueError):
                mode_history([[2]], [1], [s], dict(spec, windows_s=gates))

    def test_adjoint_against_matrix_history(self):
        from benchmarks.pulse_projection import partial

        ctx = mpmath.mp.clone()
        ctx.dps = 70
        for coupled in (False, True):
            data = partial(coupled=coupled)
            projection = data["mode_references"]["difference"]
            rows = solve(data)["mode_references"]["difference"]
            for spans in ([(0, 1, 1)], [(.25, .75, 2)], [(0, .25, 2), (.75, 1, 2)]):
                states = [ctx.matrix([0, 0, 0, 1]) for _ in range(2)]
                for i, row in enumerate(rows):
                    a, b = projection["windows_s"][i]
                    cuts = sorted({a, b, 0, 1} | {x for u,v,r in spans for x in (u,v)})
                    actual = data["segments"][i]["conductance_W_K"]
                    trial = [[1+i, 0], [0, 2-i]]
                    for j, K in enumerate((actual, trial)):
                        for x, y in zip(cuts, cuts[1:]):
                            q = sum(r for u,v,r in spans if u <= x and y <= v)
                            g = (-1)**i if a <= x and y <= b else 0
                            M = ctx.matrix([[-K[0][0], -K[0][1], 0, q],
                                            [-K[1][0], -K[1][1], 0, q],
                                            [g, g if coupled else -g, 0, 0],
                                            [0, 0, 0, 0]])
                            states[j] = ctx.expm(M*(y-x))*states[j]
                    box = row["window_J_s"]
                    self.assertLessEqual(abs(states[0][2]-states[1][2]), box["adjoint_upper"])
                    self.assertLess(box["adjoint_upper"], box["grouped_upper"])
                    lo, hi = box["joint"]
                    self.assertTrue(lo <= states[0][2] <= hi)
