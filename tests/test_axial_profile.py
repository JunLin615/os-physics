import unittest

from os_physics import solve


class ConvexThermometry(unittest.TestCase):
    def setUp(self):
        self.data = dict(kind="axial_profile", source="synthetic", position_m=[0., .01, .02],
                         temperature_K=[[300., 300.2], [301.7, 302.], [314.7, 315.]],
                         initial_K=300., alpha_per_K=2e-5, gap_m=2e-6)

    def test_endpoint_ambiguity(self):
        result = solve(self.data)
        self.assertEqual(result["clearance_comparison"], "below")
        self.assertAlmostEqual(result["mean_K"][1], 304.8)
        endpoints = solve(dict(self.data, position_m=[0., .02], temperature_K=self.data["temperature_K"][::2]))
        self.assertEqual(endpoints["clearance_comparison"], "unresolved")

    def test_incompatible(self):
        for temperatures in ([[300, 301], [309, 310], [314, 315]],
                             [[300, 301], [298, 299], [310, 312]]):
            row = solve(dict(self.data, temperature_K=temperatures))
            self.assertFalse(row["compatible"])
            self.assertNotIn("free_overlap_m", row)

    def test_loose_inner_bounds(self):
        row = solve(dict(self.data, temperature_K=[[300, 305], [303, 340], [304, 310]]))
        self.assertEqual(row["upper_vertices"], [0, 2])
        self.assertEqual(row["mean_K"], [303., 307.5])

    def test_exact_equality(self):
        row = solve(dict(self.data, position_m=[0, .5, 1], temperature_K=[[305,305]]*3,
                         alpha_per_K=.125, gap_m=.625))
        self.assertEqual(row["clearance_comparison"], "unresolved")
        self.assertEqual(row["free_overlap_m"], [0., 0.])

    def test_quadratics(self):
        for grid in ([0., .125, .25, .5, 1.], [0., .5, .51, .75, 1.]):
            y = [306+4*x+3*x*x for x in grid]
            result = solve(dict(self.data, position_m=list(grid), temperature_K=[[t-.01, t+.01] for t in y]))
            self.assertLess(result["mean_K"][0], 309.)
            self.assertGreater(result["mean_K"][1], 309.)
            self.assertEqual(result["clearance_comparison"], "above")

    def test_invalid(self):
        for args in [dict(position_m=[0., 0., .02]), dict(temperature_K=[[1., 0.]]*3),
                     dict(alpha_per_K=True), dict(gap_m=-1.)]:
            with self.assertRaises(ValueError):
                solve(dict(self.data, **args))
