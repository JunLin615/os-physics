import unittest
import numpy as np

from benchmarks.solid_gauge import case
from os_physics.patch_motion import strain, solid_surface


class SolidGauge(unittest.TestCase):
    def test_exact_thermal_gradient(self):
        for n in (1, 2, 3):
            r = strain(**case(n))
            self.assertAlmostEqual(r["mean_strain"]*1e6, 70)
            self.assertAlmostEqual(r["spatial_std"][-1]*1e6, 20*np.sqrt(2))
        self.assertLess(strain(**case(1, 1))["mean_strain"], 60e-6)

    def test_edge_order_and_frame(self):
        data = case(1)
        rows = [dict(frame=data["frame"], displacement_m=u, mid_edges=data["mid_edges"],
                     mid_displacement_m=v) for u,v in zip(data["displacement_m"],data["mid_displacement_m"])]
        rows[1]["mid_edges"] = [edge[::-1] for edge in rows[1]["mid_edges"][::-1]]
        rows[1]["mid_displacement_m"] = rows[1]["mid_displacement_m"][::-1]
        extracted = solid_surface(frame="bench", **data["surface"], snapshots=rows)
        self.assertEqual(extracted["mid_displacement_m"], data["mid_displacement_m"])
        rows[1]["frame"] = "other"
        with self.assertRaises(ValueError):
            solid_surface(frame="bench", **data["surface"], snapshots=rows)
