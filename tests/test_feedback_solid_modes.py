import unittest

import numpy as np

from benchmarks.feedback_solid_modes import compliance, growth
from benchmarks.feedback_solid_branches import setup
from benchmarks.feedback_solid_follow import follow
from os_physics import solid


class MovingRates(unittest.TestCase):
    def test_force_operator(self):
        case, *_, free = setup(2, 2, 2)
        body = case["structure"]
        d = np.zeros(len(body["nodes_m"]))
        d[free] = np.linspace(-2., 3., len(free))
        u = solid.solve(**body, delta_K=d.tolist())["displacement_m"]
        np.testing.assert_allclose(compliance(body, free) @ d[free], u, atol=1e-19, rtol=1e-10)

    def test_weak_feedback(self):
        row = follow(2, 1, 2, .2, 300.5)
        result = growth(row)
        self.assertLess(result["residual_W"], 1e-10)
        self.assertLess(result["displacement_error_m"], 1e-19)
        a, b = result["rates"]
        self.assertLess(a["real_per_s"], 0.)
        self.assertAlmostEqual(a["real_per_s"], b["real_per_s"], delta=.01)
        self.assertEqual(growth(dict(unresolved="budget")), dict(unresolved="budget"))
