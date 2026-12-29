import json
from pathlib import Path
from unittest import TestCase

import numpy as np

from os_physics import solve


class Bending(TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/bending.json").read_text())

    def test_bonded_bending(self):
        for n in (1, 2):
            for part in self.case["parts"].values():
                part["shape"] = [n]*3
            r = solve(self.case)
            f = r["fields"]
            nodes = np.asarray(r["case"]["nodes_m"])
            x, y, _ = np.vstack([nodes, nodes[f["mid_edges"]].mean(axis=1)]).T
            tip = np.maximum(x-.01, 0.)
            exact = np.column_stack([(.01*x-.005*tip)*(y-.005),
                                     -.005*x**2+.0025*tip**2, 0*x])
            np.testing.assert_allclose(f["displacement_m"]+f["mid_displacement_m"],
                                       exact, atol=1e-16)
            m = r["anchors"]["mirror"]["mirror"]
            np.testing.assert_allclose(m["path_gradient"], [0, -3e-4, 0], atol=1e-15)
            self.assertLess(m["residual_rms_m"], 1e-16)
            replay = solve(r["case"])
            self.assertEqual({key: replay[key] for key in f}, f)

    def test_moment_and_force(self):
        a = self.case["anchors"]
        del a["root"]["traction_Pa"]
        a["mirror"]["traction_Pa"]["value_Pa"] = [0, 0, 1000]
        for order in (1, 2):
            r = solve(dict(self.case, order=order))
            x, f = np.array(r["case"]["nodes_m"]), r["fields"]
            reaction = np.array(f["reaction_N"])
            if order == 2:
                x = np.vstack([x, x[f["mid_edges"]].mean(axis=1)])
                reaction = np.vstack([reaction, f["mid_reaction_N"]])
            np.testing.assert_allclose(reaction.sum(axis=0), [0, 0, -.1], atol=1e-11)
            np.testing.assert_allclose(np.cross(x, reaction).sum(axis=0),
                                       [-.0005, .002, 1e7*.01**4/12], atol=1e-13)

    def test_bad_gradient(self):
        self.case["anchors"]["mirror"]["traction_Pa"]["gradient_Pa_m"] = [0, 1, 0]
        with self.assertRaisesRegex(ValueError, "gradient_Pa_m"):
            solve(self.case)
