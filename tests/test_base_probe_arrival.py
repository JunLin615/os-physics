import unittest

import numpy as np

from benchmarks.base_probe_arrival import EDGES, analytic, independent, request
from os_physics.project import run


class Arrival(unittest.TestCase):
    def test_both_axes_before_longitudinal_front(self):
        data = request()
        material, = data["structure"]["materials"]
        self.assertEqual(material["nu"], .25)
        self.assertEqual(data["stiffness_s"], 0)
        self.assertEqual(data["mass_per_s"], 0)
        mu = material["E_Pa"]/(2*(1+material["nu"]))
        lam = 2*mu*material["nu"]/(1-2*material["nu"])
        speed = np.sqrt((lam+2*mu)/material["rho_kg_m3"])
        for probe in data["relative_probes"].values():
            self.assertLess(EDGES[-1]*speed/10000, probe["point_m"][0])
        np.testing.assert_allclose(independent(), np.array([analytic(i) for i in range(2)]).T,
                                   rtol=0, atol=1e-16)

    def test_coarse_mesh_has_spurious_early_signal(self):
        output = run(request(3), "base_history")
        self.assertEqual(output["count"], 81)
        values = []
        for axis in "xy":
            point, = output["relative_probes"][axis]["candidates"]
            values.append(point["predicted_m"])
        error = np.array(values).T-independent()
        self.assertGreater(np.linalg.norm(error[-1]), 1e-8)
