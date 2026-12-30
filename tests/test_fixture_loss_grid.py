import unittest

from benchmarks.fixture_loss_grid import interaction, study
from benchmarks.fixture_sensors import response


def fixture(beta):
    result = dict(frequency_Hz=[1.], top_rectangles_m=[[0, 1, 0, 1]],
                  reverse_z=False, alpha_per_s=1., beta_s=beta)
    for name, omega in (("base", 5.), ("refined", 6.)):
        result[name] = dict(direct=response([omega], [[4.]], [[1.]], [1.], 1., beta))
    return result


class Interaction(unittest.TestCase):
    def test_scalar(self):
        from math import tau
        def increment(omega):
            k = omega**2-tau**2
            return 1/(k+3j*tau)-1/(k+5j*tau)
        out = interaction(fixture(1.), fixture(.5))
        mixed = out["interaction_m_N"]
        expected = increment(6)-increment(5)
        self.assertAlmostEqual(mixed["real"][0][0], expected.real)
        self.assertAlmostEqual(mixed["imag"][0][0], expected.imag)
        self.assertAlmostEqual(mixed["magnitude"][0][0], abs(expected))
        tangent = 2j*tau/(36-tau**2+5j*tau)**2
        error = out["grids"]["refined"]["linear_remainder"]
        self.assertAlmostEqual(error["magnitude"][0][0], abs(increment(6)-tangent))

    def test_missing_and_mismatch(self):
        a = fixture(1.)
        b = fixture(.5)
        b["refined"]["direct"] = dict(unresolved="pole")
        self.assertEqual(interaction(a, b)["unresolved"], "pole")
        b["frequency_Hz"] = [2.]
        with self.assertRaises(ValueError):
            interaction(a, b)
        with self.assertRaises(ValueError):
            study([1.], beta_scale=-1.)
