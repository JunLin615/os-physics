import unittest

import numpy as np

from os_physics import examples, solve


class Raster(unittest.TestCase):
    def setUp(self):
        self.case = examples.load("thermal-raster")
        self.grid = self.case["grid"]
        self.spec = self.grid["faces"]["z+"]["absorption"]

    def face(self):
        return solve(self.case)["surface_exchange"]["z+"]

    def test_strips(self):
        face = self.face()
        np.testing.assert_allclose(face["absorbed_W"], [.025, .05, .025, .0175, .035, .0175])
        report = face["absorption"]
        self.assertAlmostEqual(report["covered_area_m2"], .0002)
        self.assertAlmostEqual(report["outside_W"][0], 0)
        self.assertAlmostEqual(report["mapping_residual_W"][0], 0)

    def test_explicit_spill(self):
        self.grid["origin_m"] = [.01, 0, 0]
        with self.assertRaisesRegex(ValueError, "outside"):
            self.face()
        self.spec["allow_spill"] = True
        with self.assertRaisesRegex(ValueError, "mismatch"):
            self.face()
        del self.spec["max_abs_error_W"]
        report = self.face()["absorption"]
        self.assertAlmostEqual(report["source_W"][0], .17)
        self.assertAlmostEqual(report["integrated_W"][0], .07)
        self.assertAlmostEqual(report["outside_W"][0], .1)

    def test_pulse(self):
        self.grid["capacity_J_m3K"] = 2e6
        self.case.update(initial_K=[300]*6, times_s=[0, 2, 5], path_energy=True)
        self.spec.update(axes="xy", flux_W_m2=[[[1000], [500]], [[0], [0]]], total_W=[.17, 0])
        first, last = solve(self.case)["intervals"]
        self.assertAlmostEqual(first["input_J"], .34)
        self.assertEqual(last["input_J"], 0)

    def test_registration(self):
        for edges in ([0, .01, .01], [.03, .04, .05], [0, np.nan, .02], [0, .01]):
            self.spec.update(allow_spill=True)
            self.spec["edges_m"]["x"] = edges
            with self.assertRaises(ValueError):
                self.face()

    def test_first_moments_with_spill(self):
        self.grid["origin_m"] = [.01, 0, 0]
        self.spec["allow_spill"] = True
        del self.spec["max_abs_error_W"]
        r = self.face()["absorption"]
        np.testing.assert_allclose(r["source_moment_W_m"],
                                   [[.14*.0085+.03*.0135, .17*.015, .17*.002]])
        np.testing.assert_allclose(r["covered_moment_W_m"],
                                   [[.04*.011+.03*.0135, .07*.015, .07*.002]])
        np.testing.assert_allclose(r["mapped_moment_W_m"], [[.07*.015, .07*.015, .07*.002]])

    def test_signed_zero_net_dipole(self):
        self.grid["faces"]["z+"] = dict(external_flux=self.spec, ambient_K=300, h_W_m2K=100)
        self.spec.update(edges_m=dict(x=[0, .01, .02], y=[0, .03]),
                         flux_W_m2=[[[100, -100]], [[-100, 100]]], total_W=0)
        self.case.update(initial_K=[300]*6, times_s=[0, 2, 5], capacity_J_K=[1]*6)
        r = self.face()["external_flux"]
        for key in ("source_moment_W_m", "covered_moment_W_m", "mapped_moment_W_m"):
            np.testing.assert_allclose(r[key], [[-.0003, 0, 0], [.0003, 0, 0]], atol=1e-17)
