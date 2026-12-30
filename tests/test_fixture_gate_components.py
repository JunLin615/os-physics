import unittest

from benchmarks.fixture_gate_loss import compare
from test_fixture_pulse_exposure import trace


def run(alpha, beta, effect):
    values = dict(base=0, time=0, space=effect, both=2*effect)
    return dict(axis="mechanical_layers", counts=[1]*4, mass="consistent", depth=2,
                transfer_J=1e-7, substeps=1, stations_m=[], alpha_per_s=alpha, beta_s=beta,
                rows={k: dict(duration_s=4, pulse_steps=1, first_pulse_J=[1]) for k in values},
                angle_traces={k: trace([0, 4], v, 0, 0) for k, v in values.items()})


class Components(unittest.TestCase):
    def test_additive_and_cross_coefficient_terms(self):
        out = compare(run(0, 0, 10), run(1, 2, 18), 0, 2, 1, .5, 1.5,
                      components=(run(1, 0, 13), run(0, 2, 12)))
        for name, scale in (("coarse_time", 1), ("fine_time", 2)):
            r = out[name]
            for key, coefficient in (("alpha_change", 3), ("beta_change", 2), ("interaction", 3)):
                self.assertEqual(r[key]["variable"]["minimum_nrad"], [coefficient*scale]*2)
            self.assertEqual(r["fixed"]["maximum_nrad"], [8*scale]*2)
        # The unit difference survives subtracting two much larger numbers.
        result = compare(run(0, 0, 0.), run(1, 2, 1.e20), 0, 2, 1, .5, 1.5,
                         components=(run(1, 0, 1.), run(0, 2, 1.e20)))
        self.assertEqual(result["fine_time"]["interaction"]["fixed"]["minimum_nrad"], [-2.]*2)

    def test_component_and_knot_mismatch(self):
        a, b = run(1, 0, 1), run(0, 2, 1)
        with self.assertRaises(ValueError):
            compare(run(0, 0, 0), run(1, 2, 2), 0, 2, 1, .5, 1.5, components=(b, a))
        a["angle_traces"]["base"][1]["time_s"] = 4.1
        with self.assertRaises(ValueError):
            compare(run(0, 0, 0), run(1, 2, 2), 0, 2, 1, .5, 1.5, components=(a, b))
