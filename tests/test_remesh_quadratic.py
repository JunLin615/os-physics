import unittest

import numpy as np

from benchmarks.remesh_pad import case
from os_physics import solve


class Quadratic(unittest.TestCase):
    def test_full_surface(self):
        data = case(order=2)
        data["structure"]["energy_audit"] = True
        result = solve(data)["structure"]
        model = data["structure"]
        model.pop("midpoint_loads_N")
        model.pop("loads_N")
        x = np.array(model["nodes_m"])
        faces = data["additional_sources"]["ramp"]["integrated_surface"]["faces"]
        model["tractions"] = [[face, np.outer(x[face, 1], [2e7, 0, 0]).tolist()]
                              for face in faces]
        direct = solve(data)["structure"]
        for key in ("displacement_m", "mid_displacement_m", "reaction_N", "mid_reaction_N"):
            atol = 1e-12 if key.endswith("_N") else 1e-20
            np.testing.assert_allclose(result[key], direct[key], rtol=1e-10, atol=atol)

    def test_virtual_work(self):
        model = case(.005, 2)["structure"]
        y = np.asarray(model["nodes_m"])[:, 1]
        f = np.asarray(model["loads_N"])[:, 0]
        for k in range(3):
            work = f @ y**k
            for pair, force in model["midpoint_loads_N"]:
                work += force[0]*y[pair].mean()**k
            exact = 2e7*.01*(.01**(k+2)-.005**(k+2))/(k+2)
            self.assertAlmostEqual(work, exact, places=13)

    def test_invalid_edge(self):
        data = case(order=2)
        for pair in ([1, 1], [1, 99], [1.5, 3]):
            data["structure"]["midpoint_loads_N"] = [[pair, [0, 1, 0]]]
            with self.assertRaisesRegex(ValueError, "quadratic edge"):
                solve(data)
        data = case(order=2)
        data["structure"]["order"] = 1
        with self.assertRaisesRegex(ValueError, "quadratic edge"):
            solve(data)
