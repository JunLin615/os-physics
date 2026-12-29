import unittest

import numpy as np

from benchmarks.cut_shoe import case
from benchmarks.free_shoe import reference
from os_physics import solve
from os_physics._cut_stop import mass


class CutShoe(unittest.TestCase):
    def test_affine_control(self):
        result = solve(case(1, 4, reciprocal=False))
        fields = result["fields"]
        _, heat, temperature = reference(result["case"]["structure"], 4)
        np.testing.assert_allclose(fields["temperature_K"], temperature, atol=1e-10, rtol=0.)
        self.assertAlmostEqual(sum(r["sink_J"] for r in fields["intervals"]), heat)
        stop = fields["structure"]["stop_resultants"][0]
        self.assertAlmostEqual(stop["active_area_m2"], .63e-4)
        self.assertAlmostEqual(-stop["normal_force_N"], .5*5e12*6.3e-6*.63e-4)
        self.assertAlmostEqual(stop["energy_J"], 5e12*(6.3e-6)**2*.63e-4/6)

    def test_intersection(self):
        x = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
        A = mass(x, np.array([[0, 1, 2]]), x[:, 0]-.25, x[:, 1]-.25)
        self.assertAlmostEqual(A.sum(), .125)

    def test_moving(self):
        fields = solve(case(2, 2))["fields"]
        for row, state in zip(fields["intervals"], fields["snapshots"][1:]):
            report = row["stop_feedback"]
            stop = state["structure"]["stop_resultants"][0]
            self.assertAlmostEqual(report["compression_N"], -stop["normal_force_N"])
            self.assertAlmostEqual(sum(report["nodal_heat_J"]), report["heat_J"])
            self.assertLess(abs(row["imbalance_J"]), 1e-10)
            audit = state["structure"]["elastic_energy"]["virtual_work_J"]
            self.assertLess(abs(audit["imbalance"]), 1e-12)
        self.assertGreater(fields["mechanical_intervals"][0]["stops"][0]["switched_area_m2"], 0.)

    def test_no_quadratic(self):
        model = case(1, 1, reciprocal=False)
        model["order"] = 2
        with self.assertRaisesRegex(ValueError, "clip_P1"):
            solve(model)
