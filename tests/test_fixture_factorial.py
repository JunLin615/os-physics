import unittest

from benchmarks.fixture_factorial import SIGNS, coefficients, study
from benchmarks.fixture_patch import case


class FixtureFactorial(unittest.TestCase):
    def test_orthogonal(self):
        data = [dict(signs=[a,b,c], tilt_nrad=2-3*a+4*b*c-5*a*b*c) for a,b,c in SIGNS]
        terms = coefficients(data[::-1])
        self.assertEqual(terms["mean"], 2)
        self.assertEqual(terms["modulus"], -3)
        self.assertEqual(terms["bath_rest"], 4)
        self.assertEqual(terms["modulus_bath_rest"], -5)
        self.assertIsNone(coefficients(data[:-1]))
        data[-1].pop("tilt_nrad")
        self.assertIsNone(coefficients(data))

    def test_modulus(self):
        model = case(modulus_GPa=66.5)["model"]
        self.assertEqual(model["materials"]["metal"]["E_Pa"], 66.5e9)
        with self.assertRaises(ValueError):
            case(modulus_GPa=-1.)

    def test_independent_effects(self):
        rows = study("brick")
        terms = rows["coefficients_nrad"]
        self.assertAlmostEqual(terms["modulus"], -2.91476, places=4)
        self.assertAlmostEqual(terms["bath"], 2.95761, places=4)
        self.assertGreater(terms["modulus_bath"], .03)
        self.assertTrue(all(r["compression_N"]>0 for r in rows["rows"]))
