from fractions import Fraction as F
import json
from math import comb
from pathlib import Path
import unittest

from os_physics import solve
from os_physics.type_t import emf
from os_physics.type_t_conversion import _table, _approximate, _NEGATIVE, _POSITIVE, _linear


class Conversion(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]
                               / "examples/type_t_conversion.json").read_text())

    def test_monotone(self):
        # Exact derivative Bernstein coefficients after scaling each voltage
        # half to [0,1]. No derivative sampling between display values.
        for c,x in [(_NEGATIVE,-5603),(_POSITIVE,20872)]:
            n = len(c)-2
            for k in range(n+1):
                b = sum((j+1)*F(c[j+1])*x**j*comb(k,j)/comb(n,j) for j in range(k+1))
                self.assertGreater(b,F(16,1000))
        self.assertTrue(all(a<b for a,b in zip(_table(),_table()[1:])))
        for t in range(-199,400):
            self.assertLess(abs(_approximate(emf(t))-t),.041)
            self.assertEqual(_linear(round(emf(t))),t)

    def test_common(self):
        out = solve(self.case)
        self.assertIsNone(out["reference"]["bias_K"])
        self.assertIsNone(out["inverse_fit"]["bias_K"])
        row = out["rounded_table"]
        self.assertEqual(row["zero_matches"],0)
        self.assertEqual(row["extra_K"],0)
        self.assertAlmostEqual(row["minimax_bias_K"],.01)
        self.assertAlmostEqual(row["bias_K"][0],.0095)

    def test_minimax(self):
        def pair(a,b):
            return dict(compensated_uV=[0,0],indicated_C=[a,b])
        data = dict(self.case,pairs={"x":pair(-2,-1),"y":pair(0,2),"z":pair(3,5)})
        for kind in ("reference","rounded_table","inverse_fit"):
            result = solve(data)[kind]
            self.assertEqual(result["max_gap_K"],3)
            self.assertEqual(result["extra_K"],2)
            self.assertEqual(result["minimax_bias_K"],1)
            self.assertEqual(result["active"],["z","x"])

    def test_invalid(self):
        for row in [None,{},dict(indicated_C=[1,0],compensated_uV=[0,0]),
                    dict(indicated_C=[1,2],compensated_uV=[-5700,0])]:
            with self.assertRaises(ValueError):
                solve(dict(self.case,pairs={"item":row}))
