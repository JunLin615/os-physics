import unittest

from os_physics import solve
from os_physics.type_t import emf, temperature


class TypeT(unittest.TestCase):
    def test_nist_9_3_2(self):
        for t, voltage, tolerance in [(-189.3442, -5427.39, .005), (-38.8344, -1434.23, .005),
                                      (29.7646, 1186.8, .05), (156.5985, 7036.4, .05),
                                      (231.928, 11013.2, .05), (321.069, 16095.2, .05)]:
            self.assertAlmostEqual(emf(t), voltage, delta=tolerance)

    def test_roundtrip(self):
        for t in range(-200, 401, 5):
            self.assertAlmostEqual(temperature(emf(t)), t, delta=1e-7)
            case = dict(kind="type_t", reference_C=23., compensation_C=23., hot_C=t)
            self.assertEqual(solve(case)["indicated_C"], t)

    def test_compensation(self):
        case = dict(kind="type_t", reference_C=25., compensation_C=0.)
        row = solve(dict(case, hot_C=50.))
        self.assertAlmostEqual(row["rise_K"], 25.)
        self.assertAlmostEqual(row["indicated_C"], 26.2708023)
        for key in ("wire_uV", "indicated_C"):
            self.assertAlmostEqual(solve(dict(case, **{key: row[key]}))["hot_C"], 50.)
        self.assertAlmostEqual(solve(dict(case, wire_uV=0.))["indicated_C"], 0.)

    def test_out_of_range(self):
        for args in ({}, {"hot_C": True}, {"hot_C": -201.}, {"wire_uV": 0., "hot_C": 25.},
                     {"indicated_C": 400.}, {"wire_uV": -9999.}):
            with self.assertRaises(ValueError):
                solve(dict(kind="type_t", reference_C=25., compensation_C=0., **args))

    def test_positive_slope_and_curvature(self):
        from fractions import Fraction
        from math import comb
        from os_physics.type_t import _NEG, _POS
        # Exact Bernstein coefficients of the two derivatives on 100 °C panels.
        for coeff, start, stop in ((_NEG, -200, 0), (_POS, 0, 400)):
            d = list(map(Fraction, coeff))
            for lower, upper in ((15, 63), (0, .5)):
                d = [i*c for i, c in enumerate(d) if i]
                n = len(d)-1
                for a in range(start, stop, 100):
                    power = [100**i*sum(comb(j, i)*d[j]*a**(j-i) for j in range(i, n+1))
                             for i in range(n+1)]
                    for k in range(n+1):
                        coeff = sum(power[i]*comb(k, i)/comb(n, i) for i in range(k+1))
                        self.assertGreater(coeff, lower)
                        self.assertLess(coeff, upper)
        self.assertEqual(_NEG[:2], _POS[:2])

    def test_common_terminal(self):
        args = dict(kind="type_t", compensation_C=0.)
        for a, b in ((12., 12.2), (-20., -10.), (0., -1.), (5., 5.)):
            pair = [[x-.005, x+.005] for x in (a, b)]
            r = solve(dict(args, reference_C=[20., 30.], indication_pair_C=pair))
            def values(c, bounds):
                return [solve(dict(args, reference_C=c, indicated_C=x))["rise_K"] for x in bounds]
            diff = [v-u for c in range(20, 31) for u in values(c, pair[0]) for v in values(c, pair[1])]
            self.assertEqual(r["shared_difference_K"], [min(diff), max(diff)])
            if a == 12.:
                self.assertGreater(min(diff), 0.)
                self.assertLess(r["separate_difference_K"][0], 0.)

    def test_pair_errors(self):
        data = dict(kind="type_t", reference_C=[10., 20.], compensation_C=0.,
                    indication_pair_C=[[10., 11.], [12., 12.]])
        for update in (dict(reference_C=5.), dict(indicated_C=4.), dict(reference_C=[1., -1.]),
                       dict(indication_pair_C=[[1., 2.]]), dict(indication_pair_C=[[0., 1.], [2., 1.]])):
            with self.assertRaises(ValueError):
                solve(dict(data, **update))

    def test_limited_terminal_separation(self):
        case = dict(kind="type_t", reference_C=[20., 30.], compensation_C=0.,
                    indication_pair_C=[[11.995, 12.005], [12.195, 12.205]])
        for d, key in [(0., "shared_difference_K"), (10., "separate_difference_K")]:
            result = solve(dict(case, terminal_difference_K=d))
            self.assertEqual(result["coupled"]["difference_K"], result[key])
        for d in (7.6, 7.7):
            row = solve(dict(case, terminal_difference_K=d))["coupled"]
            self.assertEqual(row["difference_K"][0] > 0., d == 7.6)
            low = row["lower_witness"]
            a, b = low["terminals_C"]
            self.assertLessEqual(b-a, d)
            self.assertTrue(20 < a < b < 30)
            self.assertEqual(low["difference_K"] < 0., d == 7.7)
            fine = solve(dict(case, terminal_difference_K=d, panels=128))["coupled"]
            self.assertGreaterEqual(fine["difference_K"][0], row["difference_K"][0])
            self.assertLessEqual(fine["difference_K"][1], row["difference_K"][1])
        with self.assertRaises(ValueError):
            solve(dict(case, terminal_difference_K=-1.))
        with self.assertRaises(ValueError):
            solve(dict(case, panels=0))
