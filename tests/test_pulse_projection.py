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
