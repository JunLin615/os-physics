import json
from pathlib import Path
import unittest

import numpy as np

from os_physics.gmsh import import_solid
from os_physics.workflow import solve


def request():
    return json.loads((Path(__file__).parents[1]/"studies/import_solid.json").read_text())


class TaggedCase(unittest.TestCase):
    def test_pressure_and_unloaded_modes(self):
        result = solve(source="synthetic", inputs={"job": request()}, steps=[
            dict(name="part", analysis="import_solid", case="inputs/job"),
            dict(name="loaded", case="steps/part/fields/case"),
            dict(name="free", case="steps/part/fields/unloaded")])["steps"]
        stat = result["loaded"]["fields"]
        np.testing.assert_allclose(np.sum(stat["reaction_N"], axis=0), [-5, 5, 5])
        modes = result["free"]["fields"]
        self.assertAlmostEqual(modes["mass_kg"], 2500*.01**3/6)
        self.assertTrue(all(f > 0 for f in modes["frequency_Hz"]))
        self.assertEqual(modes["metadata"]["node_tags"], [10, 30, 20, 50])
        self.assertNotIn("tractions", result["free"]["case"])

    def test_named_vector_load_and_edge_clamp(self):
        from os_physics import solve as model
        data = dict(request(), free_modes=None, order=2, pressure_Pa={},
                    traction_Pa={"loaded face": [1000, 0, 0]}, gravity_m_s2=[0, 0, -10])
        case = import_solid(**data)["case"]
        self.assertEqual(len(case["midpoint_axes"]), 9)
        out = model(case)
        force = np.sum(out["reaction_N"], axis=0)+np.sum(out["mid_reaction_N"], axis=0)
        np.testing.assert_allclose(force, [-1000*.01**2*3**.5/2, 0, 25000*.01**3/6], atol=1e-12)

    def test_reject(self):
        for changes in (dict(order=2), dict(fixed_axes={"moved": [0]}),
                        dict(fixed_axes={"clamp": [False]}), dict(free_modes=4),
                        dict(traction_Pa={"loaded face": [1, 2, 3]})):
            with self.assertRaises(ValueError):
                import_solid(**dict(request(), **changes))
        data = request()
        data["mesh"]["placement"]["origin_m"][0] += .01
        with self.assertRaisesRegex(ValueError, "loaded face"):
            import_solid(**data)
