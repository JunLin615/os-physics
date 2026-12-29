import unittest

import numpy as np

from benchmarks.feedback_coherent import average, rule


class LinearGain(unittest.TestCase):
    def test_correlated_tangent(self):
        mass = np.array([.75, .25])
        wave = np.array([-1., 1.])
        bary = np.array([[.8, .2, 0], [0, .2, .8]])
        row = average(mass, np.zeros(2), wave, bary=bary, vertex_error=.25)
        # Vertex moments -0.6, -0.1 and +0.2 cancel partially.
        self.assertAlmostEqual(row["vertex_radius"], .225)
        angle = np.arcsin(.225/.5)
        gain = .25*np.exp(1j*(np.pi/2-angle))*np.array([-1, -1, 1])
        perturbed = mass @ (wave*(1+bary @ gain))
        self.assertAlmostEqual(abs(np.angle(perturbed/(-.5))), row["phase_half_width_rad"])

    def test_linear_field_integrals(self):
        # E[b_i b_j] = (1 + delta_ij)/12 under uniform triangle area.
        b, mass = rule(3, [1]*3)
        field = np.array([1j, 1, -2])
        result = average(mass, np.zeros(len(b)), b @ field, bary=b)
        moments = np.array(result["vertex_moments"]) @ [1, 1j]
        np.testing.assert_allclose(moments, (field.sum()+field)/12, atol=1e-14)

    def test_allowance_includes_zero(self):
        b, mass = rule(3, [1]*3)
        args = mass, np.zeros(len(b)), np.ones(len(b))
        row = average(*args, bary=b, vertex_error=.2, relative_error=.1,
                      common_error=.1, integration_error=.34)
        self.assertAlmostEqual(row["integration_radius"], .34*1.8)
        self.assertIn("unresolved", row)
        for kw in [dict(vertex_error=.1), dict(vertex_error=.1, bary=b*2),
                   dict(integration_error=-1), dict(vertex_error=np.nan)]:
            with self.assertRaises(ValueError):
                average(*args, **kw)
