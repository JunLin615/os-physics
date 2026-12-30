import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import mesh, solve


class StressExtrema(unittest.TestCase):
    def setUp(self):
        path = Path(__file__).resolve().parents[1]/"examples/thermal_solid.json"
        self.data = json.loads(path.read_text())

    def test_compression_hidden_from_mechanical_nodes(self):
        self.data["mechanics"].pop("thermal_region_weights")
        for order in (1, 2):
            self.data["mechanics"]["order"] = order
            result = solve(self.data)["mechanics"]
            detail = result["stress_extrema"]
            self.assertLess(detail["mean_difference_Pa"], 1e-6)
            for cell in detail["cells"]:
                self.assertAlmostEqual(cell["principal_min"]["value_Pa"], -22.4e6)
                self.assertAlmostEqual(cell["principal_min"]["point_m"][0], .01)
                self.assertAlmostEqual(cell["principal_max"]["value_Pa"], -8.4e6)
                self.assertLess(cell["von_mises_max"]["value_Pa"], 1e-6)
        self.data.pop("mechanics")
        with self.assertRaises(ValueError):
            solve(self.data)

    def test_quadratic_axial_displacement(self):
        # Exact strain 1e-4 x/L. A body load balances the axial
        # stress gradient and the positive end carries 7 MPa.
        target = mesh.solve(**self.data["target"])
        options = dict(order=2, material_ids=[0]*6,
                       fixed=[3*i+j for i in target["node_sets"]["x-"] for j in range(3)],
                       materials=[dict(E_Pa=7e10, nu=0., rho_kg_m3=1000.)],
                       gravity_m_s2=[-350000., 0., 0.],
                       tractions=[[face, [7e6, 0., 0.]] for face in target["faces"]["x+"]])
        detail = solve(dict(self.data, mechanics=options))["mechanics"]["stress_extrema"]
        self.assertLess(detail["mean_difference_Pa"], 1e-6)
        for r in detail["cells"]:
            np.testing.assert_allclose(r["min_Pa"], np.zeros(6), atol=1e-6)
            np.testing.assert_allclose(r["max_Pa"], [7e6, 0., 0., 0., 0., 0.], atol=1e-6)
            self.assertAlmostEqual(r["von_mises_max"]["value_Pa"], 7e6, delta=1e-6)
            self.assertAlmostEqual(r["principal_max"]["point_m"][0], .02)

    def test_shear_invariants(self):
        from os_physics._thermal_extrema import _invariants

        s = np.array([[2., 2., 2., 0., -3., 0.]])
        lo, hi, vm = _invariants(s)
        self.assertAlmostEqual(lo[0], -1.)
        self.assertAlmostEqual(hi[0], 5.)
        self.assertAlmostEqual(vm[0], 3*np.sqrt(3))
