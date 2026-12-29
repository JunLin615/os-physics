import unittest

import numpy as np

from benchmarks.bore import case, compare
from os_physics import solve


class Pressure(unittest.TestCase):
    def test_inward(self):
        for order in (1, 2):
            for ids in ([0, 1, 2], [0, 2, 1]):
                request = dict(kind="solid", frame="bench", nodes_m=np.eye(4, 3).tolist(),
                               tetrahedra=[[0, 1, 2, 3]], material_ids=[0], fixed=list(range(12)),
                               order=order, materials=[dict(E_Pa=1e9, nu=.25)],
                               tractions=[[ids, dict(pressure_Pa=[3*(i+1) for i in ids])]])
                result = solve(request)
                x = np.array(request["nodes_m"])
                forces = np.array(result["reaction_N"])
                if order == 2:
                    x = np.vstack((x, x[result["mid_edges"]].mean(axis=1)))
                    forces = np.vstack((forces, result["mid_reaction_N"]))
                np.testing.assert_allclose(forces.sum(axis=0), [3]*3)
                center = np.array([21, 24, 27])/72
                np.testing.assert_allclose(np.cross(x, forces).sum(axis=0), np.cross(center, [3]*3))

    def test_insert(self):
        result = compare(case(2, 16, 2))
        self.assertLess(result["worst_vertex_nm"], .7)
        invalid = case(1, 4, 1)
        invalid["tractions"][0][1]["pressure_Pa"] = [1,2]
        with self.assertRaisesRegex(ValueError, "pressure_Pa"):
            solve(invalid)
