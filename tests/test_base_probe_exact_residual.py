from decimal import Decimal, localcontext
from fractions import Fraction as Q
import unittest

from benchmarks.base_probe_continuum_residual import study as estimate
from benchmarks.base_probe_exact_residual import gradient, lag, primitive, study


class ExactResidual(unittest.TestCase):
    def test_opposite_primitives(self):
        for axis, end in ((0, 1), (1, -1), (2, -1)):
            values = {(i, i, i, 0): Q(i+1, 7) for i in range(5)}
            anti = primitive(values, axis, end)
            self.assertEqual(sum(v*end**k[axis] for k, v in anti.items()), 0)
            check = values.copy()
            for k, v in gradient(anti, axis):
                check[k] = check.get(k, 0)+v
            self.assertFalse(any(check.values()))

    def test_signed_lag(self):
        with localcontext() as context:
            context.prec = 60
            decay = Q(Decimal("-.2").exp())
        for sign in (-1, 1):
            y, area = lag(Q(1, 1000), (Q(sign), Q(sign)), Q(0), Q(0), Q(0))
            for pair, value in ((y, sign*decay), (area, sign*(1-decay)/200)):
                self.assertLessEqual(pair[0], value)
                self.assertGreaterEqual(pair[1], value)

    def test_independent_orthogonality_and_gauss(self):
        exact = study(2, 1, 1, 2)
        trial = estimate(2, 1, 1, 2)
        for i, row in enumerate(exact["rows"]):
            self.assertAlmostEqual(row["approximate_m"], trial["estimated_envelope_m"][i], places=12)
            self.assertAlmostEqual(row["approximate_trial_m"], trial["trial_exposures_m"][i], places=13)
            lower, upper = map(Q, row["enclosure_m"])
            self.assertLess(lower, -Q(1, 10**8))
            self.assertGreater(upper, Q(1, 10**8))
            self.assertGreaterEqual(Q(row["bound_m"])**2,
                                    5000*Q(row["work_J_s"])*Q(exact["compliance_m_N"]))
