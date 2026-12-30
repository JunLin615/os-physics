from fractions import Fraction as Q
import math
import unittest

from benchmarks.layer_meter import meter
from os_physics import solve
from os_physics._section_meter import compare


def setup(forces, observed):
    sections = {k: dict(positive_normal_force_N=[0, f, 0]) for k, f in forces.items()}
    spec = dict(source="synthetic", axis="y", gain=[.5, 2], zero_N=[-2, 2],
                model_error_N=dict.fromkeys(forces, 0),
                observations={k: dict(value_N=f, error_N=0) for k, f in observed.items()})
    return sections, spec


class Meter(unittest.TestCase):
    def test_replay(self):
        cold = solve(meter())["mechanics"]["section_meter"]
        self.assertTrue(all(cold["individual"].values()))
        self.assertFalse(cold["compatible"])
        self.assertGreater(Q(cold["conflict"]["lower_gain"]), Q(cold["conflict"]["upper_gain"]))
        fitted = solve(meter(center=91.5))["mechanics"]["section_meter"]
        self.assertTrue(fitted["compatible"])
        lo, hi = fitted["held_out_N"]["full-"]
        self.assertTrue(353 < lo < 354 < hi < 355)

    def test_singleton_and_negative_holdout(self):
        data, spec = setup(dict(a=0, b=3, c=-4), dict(a=1, b=3))
        result = compare(data, spec)
        self.assertEqual(result["witness"], dict(gain="2/3", zero_N="1"))
        lo, hi = result["held_out_N"]["c"]
        self.assertLess(Q(lo), Q(-5, 3))
        self.assertGreater(Q(hi), Q(-5, 3))
        self.assertEqual(math.nextafter(lo, math.inf), hi)

    def test_envelope_kink(self):
        # |z| <= .5 and |2g+z-2| <= .5. At g=1 extrema of g+z
        # are .5 and 1.5, while both outer gain endpoints give 1.
        data, spec = setup(dict(a=0, b=2, c=1), dict(a=0, b=2))
        for row in spec["observations"].values():
            row["error_N"] = .5
        result = compare(data, spec)
        self.assertEqual(result["gain"], [.5, 1.5])
        self.assertEqual(result["held_out_N"]["c"], [.5, 1.5])

    def test_parallel_and_exact_touch(self):
        data, spec = setup(dict(a=0, b=0), dict(a=0, b=1))
        self.assertIn("parallel", compare(data, spec)["conflict"])
        spec["model_error_N"]["a"] = .5
        self.assertEqual(compare(data, spec)["gain"], [2, 2])
        spec["model_error_N"]["a"] = math.nextafter(.5, 0.)
        self.assertFalse(compare(data, spec)["compatible"])

    def test_reject(self):
        data, spec = setup(dict(a=0), dict(a=1))
        for bad in (dict(gain=[0, 1]), dict(observations={}), dict(axis="Y"),
                    dict(zero_N=[1, -1]), dict(source=" "), dict(model_error_N={}),
                    dict(model_error_N={"a": -1}), dict(model_error_N={"a": True})):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                compare(data, dict(spec, **bad))
        model = meter()
        del model["stress_sections"]
        with self.assertRaisesRegex(ValueError, "stress_sections"):
            solve(model)
