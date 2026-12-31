import json
from pathlib import Path
import unittest
import numpy as np
from os_physics import solve


class Window(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/window.json").read_text())

    def test_rebuild(self):
        for shape, order in [([4, 4, 2], 1), ([3, 2, 3], 2)]:
            self.case["parts"]["block"]["shape"] = shape
            result = solve(dict(self.case, order=order))
            pad = result["anchors"]["pad"]
            self.assertAlmostEqual(pad["area_m2"], 5e-5)
            np.testing.assert_allclose(pad["centroid_m"], [.02, .0075, .005])
            fields = result["fields"]
            self.assertAlmostEqual(sum(fields["sink_W"]), 1)
            state = fields["structure"]
            x = np.array(result["case"]["structure"]["nodes_m"])
            reactions = np.array(state["reaction_N"])
            if order == 2:
                x = np.vstack((x, x[state["mid_edges"]].mean(axis=1)))
                reactions = np.vstack((reactions, state["mid_reaction_N"]))
            np.testing.assert_allclose(reactions.sum(axis=0), [-5, 0, 0], atol=1e-8)
            np.testing.assert_allclose(np.cross(x, reactions).sum(axis=0), [0, -.025, .0375], atol=1e-10)
            free = (x[:, 0] != 0) | (x[:, 1] > .005)
            np.testing.assert_allclose(reactions[free], 0, atol=1e-8)

    def test_miss(self):
        for delta in (.001, -.001):
            self.case["anchors"]["pad"]["window_m"][0][1] = .005+delta
            with self.assertRaisesRegex(ValueError, "window_m"):
                solve(self.case)
        self.case["anchors"]["pad"] = dict(part="block", point_m=[0,0,0], window_m=[])
        with self.assertRaisesRegex(ValueError, "window_m"):
            solve(self.case)

    def test_resultants_across_footprint_changes(self):
        pad = self.case["anchors"]["pad"]
        del pad["traction_Pa"]
        pad["force_N"] = [5., 0., -2.]
        flux = self.case["thermal"]["additional_sources"]["heater"]["surface_flux"]
        del flux["inward_W_m2"]
        flux["power_W"] = 1.
        for start, order in ((.005, 1), (0., 2)):
            pad["window_m"][0][1] = start
            result = solve(dict(self.case, order=order))
            self.assertAlmostEqual(sum(result["fields"]["sink_W"]), 1.)
            np.testing.assert_allclose(result["cartesian"]["force_N"], [-5, 0, 2], atol=1e-8)
            y = (.01+start)/2
            np.testing.assert_allclose(result["cartesian"]["moment_Nm"],
                                       [2*y, -.065, 5*y], atol=1e-10)
        flux["inward_W_m2"] = 10
        with self.assertRaisesRegex(ValueError, "power_W"):
            solve(self.case)
        pad["pressure_Pa"] = 1
        with self.assertRaisesRegex(ValueError, "force_N"):
            solve(self.case)
