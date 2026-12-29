import unittest

import numpy as np

from benchmarks.fixture_common import study


class CommonFlux(unittest.TestCase):
    def test_registered_load(self):
        row = study(points_m=[[.01923,.00271,.00041], [.018,.001,.0001]])
        self.assertAlmostEqual(row["cut_W"], .39995065)
        for method in ("P1", "Q2"):
            receiver = row["receivers"][method]
            self.assertLess(abs(receiver["power_error_W"]), 1e-13)
            self.assertLess(abs(receiver["balance_W"]), 1e-11)
            np.testing.assert_allclose(receiver["moment_error_Wm"], 0., atol=1e-15)
            probe, edge = receiver["local"]
            self.assertIn("thermal_unresolved", edge)
            self.assertIn("mechanical_unresolved", edge)
            self.assertEqual(probe["thermal"]["gradient_K_m"], probe["mechanical"]["gradient_K_m"])
            stress = np.asarray(probe["mechanical"]["stress_Pa"])
            np.testing.assert_allclose(stress, stress.T)
            self.assertLess(stress[2,2], -700.)
        self.assertAlmostEqual(row["receivers"]["P1"]["tilt_nrad"], 12.99634, places=4)
        self.assertAlmostEqual(row["receivers"]["Q2"]["tilt_nrad"], 18.55113, places=4)

    def test_invalid(self):
        for options in (dict(source="P2"), dict(plane=0), dict(layers=1.5)):
            with self.assertRaises(ValueError):
                study(**options)
