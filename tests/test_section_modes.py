import unittest
from os_physics._section_meter import compare
from test_section_meter import setup


class ForceModes(unittest.TestCase):
    def test_two_independent_sources(self):
        data, spec = setup(dict(a=0, b=0, c=0), dict(a=1, b=0))
        spec.update(gain=[1, 1], zero_N=[0, 0], shared_modes_N={
            "sum": dict(a=1, b=1, c=0), "difference": dict(a=1, b=-1, c=2)})
        result = compare(data, spec)
        self.assertEqual(result["amplitude"], {"sum": [.5, .5], "difference": [.5, .5]})
        self.assertEqual(result["held_out_N"]["c"], [1, 1])
        spec["observations"]["b"]["value_N"] = 2
        result = compare(data, spec)
        self.assertTrue(all(result["individual"].values()))
        self.assertFalse(result["compatible"])
        self.assertEqual(result["minimum_extra"]["exact_N"], "1/2")

    def test_degenerate(self):
        data, spec = setup(dict(a=0, b=0), dict(a=0))
        spec.update(gain=[1, 1], zero_N=[0, 0], shared_modes_N={
            "one": dict(a=1, b=-2), "two": dict(a=1, b=-2)})
        result = compare(data, spec)
        self.assertEqual(result["held_out_N"]["b"], [0, 0])
        self.assertEqual(result["amplitude"]["one"], [-1, 1])

    def test_invalid(self):
        data, spec = setup(dict(a=1), dict(a=1))
        for value in ({}, {"": dict(a=0)}, {"x": {}}, [], {"x": dict(a=False)}):
            with self.assertRaises(ValueError):
                compare(data, dict(spec, shared_modes_N=value))
        with self.assertRaises(ValueError):
            compare(data, dict(spec, shared_mode_N=dict(a=1), shared_modes_N={"one": dict(a=1)}))
