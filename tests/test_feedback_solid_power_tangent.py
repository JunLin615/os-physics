import unittest

from benchmarks.feedback_solid_trace_growth import rates, search


class PowerTangent(unittest.TestCase):
    def test_resolved_power_difference(self):
        watts, h = 3.47805, 1e-6
        result = search(4, 2, 3, watts, [13., 13.8])
        seeds = [row["temperature_K"] for row in result["candidates"]]
        self.assertEqual(len(seeds), 2)
        changes = [search(4, 2, 3, p, (), nodal_seeds=seeds) for p in (watts-h, watts+h)]
        for i, row in enumerate(rates(result, (.0001,))["candidates"]):
            step, = row["rates"]
            j = step["peak_node"]
            a, b = [r["candidates"][r["trials"][i]["candidate"]]["temperature_K"][j]
                    for r in changes]
            slope = (b-a)/(2*h)
            self.assertAlmostEqual(slope, step["node_slope_K_W"], delta=.002)
            self.assertLess(step["tangent_residual_W_W"], 1e-7)
            self.assertLess(slope*step["real_per_s"], 0.)
