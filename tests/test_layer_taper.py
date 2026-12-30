import unittest
import numpy as np

from benchmarks.layer_sections import case
from benchmarks.layer_taper import model
from os_physics import solve


class Taper(unittest.TestCase):
    def test_axial_gradient(self):
        data = case(heated=False)
        data["stress_sections"] = {
            name: dict(frame="plate", side="+", lower_m=[0, .005, 0], upper_m=[.02, .005, .01],
                       taper_peak_m=[x, .005, .01])
            for name, x in (("left", 0), ("right", .02))}
        rows = solve(data)["mechanics"]["stress_sections"]
        for key, x in (("left", .005), ("right", .015)):
            row = rows[key]
            self.assertAlmostEqual(row["effective_area_m2"], .0002/9)
            self.assertAlmostEqual(row["mean_stress_Pa"][0], 350e6*x, delta=1e-5)

    def test_fixed_temperature_gradient(self):
        data = case()
        data["mechanics"].update(order=1, fixed=list(range(36)), material_ids=[0]*12)
        data["rise_K"] = np.tile(np.linspace(10., 14., 4), 4).tolist()
        data["stress_sections"] = dict(z=dict(frame="plate", side="-", lower_m=[0, 0, .007],
                                              upper_m=[.02, .01, .007], taper_peak_m=[.02, 0, .007]))
        row = solve(data)["mechanics"]["stress_sections"]["z"]
        pressure = 7e10*1e-5*13/(1-2*.23)
        np.testing.assert_allclose(row["positive_normal_force_N"], [0, 0, -pressure*.0002/9])

    def test_mesh_disagreement(self):
        rows = solve(model(6, 2))["mechanics"]["stress_sections"]
        for label in ("d11", "d12", "d22"):
            self.assertGreater(rows[label+"-00"]["mean_stress_Pa"][0], 0)
            self.assertLess(rows[label+"-11"]["mean_stress_Pa"][0], 0)

    def test_bad_corner(self):
        data = model(2, 1)
        for peak in ([0, .001, 0], [0, False, 0], [0, 0], None, [1, 0, 0]):
            data["stress_sections"]["d11-00"]["taper_peak_m"] = peak
            with self.assertRaisesRegex(ValueError, "corner"):
                solve(data)
