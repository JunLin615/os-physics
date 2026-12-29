import unittest

from scipy.integrate import quad

from benchmarks.enthalpy_wave import C, END, L, V, compare, h, reference, rise


class EnthalpyWave(unittest.TestCase):
    def test_reference_boundary_energy(self):
        # Integrate the continuous inward power independently of the volume integral.
        def power(t):
            s = V*t/L
            return L**2*V*C*(h(rise(s+1))-h(rise(s)))

        exact = reference()
        self.assertAlmostEqual(quad(power, 0, END)[0], exact["stored_J"], places=9)
        self.assertAlmostEqual(exact["mid_K"], 316.61977826)
        self.assertAlmostEqual(exact["mid_W"], -1.43716943)
        self.assertAlmostEqual(exact["lift_m"]*1e6, 2.04073545)

    def test_space_and_time_cancellation(self):
        coarse = compare(2, 8)
        fine = compare(4, 8)
        shorter = compare(4, 32)
        self.assertLess(fine["max_lift_error_m"], coarse["max_lift_error_m"]/2)
        self.assertLess(abs(fine["stored_error_J"]), .02)
        self.assertLess(abs(fine["mid_error_K"]), .001)
        self.assertLess(shorter["mid_error_K"], -.002)
        self.assertLess(shorter["max_imbalance_J"], 1e-9)
        self.assertGreater(shorter["power_error_W"]["minus"], .05)
        self.assertLess(shorter["power_error_W"]["plus"], -.04)
