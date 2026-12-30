import unittest

import numpy as np

from benchmarks.feedback_normal import independent, local, setup
from benchmarks.feedback_stack import reference
from os_physics import solve


class Normals(unittest.TestCase):
    def test_compatible_thermal_gradient(self):
        case, _, _ = setup(45., 2)
        case["structure"]["midpoint_axes"] = []
        result = solve(case)
        d0, d1 = np.array(result["temperature_K"][:2])-300
        tilt = np.degrees(np.arctan2(2e-5*d0, 1+2e-5*d1))
        for angle in (0., 45., 70.):
            np.testing.assert_allclose(local(case, result["structure"], angle),
                                       [angle, angle+tilt], rtol=0, atol=1e-12)
        with self.assertRaisesRegex(ValueError, "back"):
            local(case, result["structure"], 89.99)

    def test_no_expansion(self):
        _, beam, law = setup(45., 2)
        fixed = reference(beam, law)
        np.testing.assert_allclose(independent(45., beam, law, 0.), fixed, rtol=0., atol=1e-10)
        self.assertGreater(max(abs(independent(45., beam, law, 2e-5)-fixed)), 1e-4)
