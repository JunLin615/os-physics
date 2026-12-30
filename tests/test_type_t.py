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
