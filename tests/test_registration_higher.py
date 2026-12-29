import unittest
from unittest.mock import patch

import numpy as np
from scipy.sparse import diags

from benchmarks.registration_higher import audit


def system(model, xyz):
    # Each drive excites one oscillator. Only the xz term enters translation,
    # and only the three-way product enters twist.
    x, y, z = xyz
    k = diags([1., 2., 3.])*1.e8
    load = np.array([[0., 0.], [x*z, 0.], [0., x*y*z]])*1.e8
    taps = np.array([[0., 1., 0.], [0., 0., 1.]])
    return diags(np.ones(3)), k, k*2.e-6, load, taps


class HigherModes(unittest.TestCase):
    @patch("benchmarks.registration_higher.operators", system)
    def test_mixed_effects_and_full_span(self):
        # One eigenmode plus two static shapes span all three coordinates.
        for damping in ("mass", "solid_stiffness"):
            result = audit(n=1, modes=[1], steps=[128, 32], center_us=100., damping=damping)
            self.assertEqual(result["finest_steps"], 128)
            for table in (result["full"], result["step_minus_finest"]["32"]):
                a, b = table["corners_nrad"]["base"]
                self.assertGreater(abs(a), 1.e-9)
                self.assertGreater(abs(b), 1.e-9)
                np.testing.assert_allclose(table["contrasts_nrad"]["xz"], [a, b], atol=1.e-12)
                np.testing.assert_allclose(table["contrasts_nrad"]["xyz"], [0., b], atol=1.e-12)
            errors = result["projected_minus_finest"]["1"]["corners_nrad"]
            np.testing.assert_allclose(list(errors.values()), 0., atol=1.e-5)

    def test_resonant_gate(self):
        # With a unit mass and matching bed frequency, the exact response to
        # the moving base before pulse end has a secular t*cos(w*t) term.
        w = 2*np.pi*8192

        def oscillator(model, xyz):
            m, _, _, load, taps = system(model, xyz)
            k = diags([.5, 1., 2.])*w**2
            return m, k, k*0., load*w**2/1.e8, taps

        def primitive(t):
            return t*t/(2*w)+t*np.sin(w*t)/(2*w**2)+2*np.cos(w*t)/w**3

        with patch("benchmarks.registration_higher.operators", oscillator):
            result = audit(n=1, modes=[1], steps=[32, 256], center_us=100.)
        a, b = result["gate_s"][0]
        exact = (primitive(b)-primitive(a))/(b-a)*1.e9/.075
        full = result["full"]["corners_nrad"]["base"][0]
        modal = result["projected_minus_finest"]["1"]["corners_nrad"]["base"][0]
        coarse = result["step_minus_finest"]["32"]["corners_nrad"]["base"][0]
        self.assertAlmostEqual(full+modal, exact, delta=1.e-9)
        self.assertLess(abs(full-exact), abs(coarse)/1000)

    def test_invalid_combinations(self):
        for args in (dict(steps=[]), dict(steps=[12]), dict(modes=[3, 3]),
                     dict(n=0), dict(damping="both"), dict(rate=np.nan)):
            with self.assertRaises(ValueError):
                audit(**args)
