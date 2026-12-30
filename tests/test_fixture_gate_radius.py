import unittest

from benchmarks.fixture_gate_radius import bracket
from test_fixture_pulse_exposure import trace


class TimingRadius(unittest.TestCase):
    def test_linear_level_controls_threshold(self):
        zero = trace([0, 4], 0, 0, 0)
        negative = trace([0, 4], -1, 0, 0)
        positive = trace([0, 4], 1.875, -1, 0)
        def run(n, coarse, fine):
            return dict(axis="mechanical_layers", substeps=n, rows=dict.fromkeys(
                ("base", "space", "time", "both"), {}),
                angle_traces=dict(base=zero, space=coarse, time=zero, both=fine))
        a, b = run(1, negative, positive), run(2, positive, negative)
        # Worst second level is 1.875 - (1+r) - (1+r)/2.
        r = bracket(a, b, 1, 1, .125, .375, iterations=6)
        self.assertEqual(r["threshold_s"], [.25-1/256, .25])
        self.assertEqual(r["trials"][2]["status"], "violated")
        self.assertIn("unresolved", bracket(a, b, 1, 1, .25, .375))
        with self.assertRaises(ValueError):
            bracket(a, b, 1, 1, .125, .375, signs=[0, 1, 1])
