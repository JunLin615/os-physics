import unittest

from benchmarks.shoe_drive_events import ramp
from benchmarks.shoe_unload import compare, equivalent


class Unload(unittest.TestCase):
    def test_release(self):
        result = compare()
        first, release, close = result["equivalent"]["steps"]
        self.assertAlmostEqual(first["spring_J"], 12.5e-6, delta=1e-18)
        self.assertEqual(release["drive_work_J"], 0.)
        self.assertAlmostEqual(release["dissipated_J"], 25e-6, delta=1e-18)
        self.assertEqual(close["dissipated_J"], 0.)
        self.assertAlmostEqual(close["position_m"], 3.25e-6, delta=1e-18)
        a, b, c = result["trials"][:3]
        self.assertLess(a["dissipated_J"], 25e-6)
        self.assertGreater(b["dissipated_J"], 25e-6)
        self.assertAlmostEqual(c["dissipated_J"], 25e-6, delta=1e-18)

    def test_constant_pressure(self):
        for command in (5., -5.):
            ref = ramp([1.], [2.], command, 3., 2., mu=1., kt_Pa_m=1.)
            row = equivalent([1., 1.], 2., [0., command], [0., 3.], 2., mu=1., kt_Pa_m=1.)
            step, = row["steps"]
            for field in ("sliding_m2_s", "drive_work_J", "dissipated_J"):
                self.assertAlmostEqual(step[field], ref[field])
            self.assertAlmostEqual(step["position_m"], ref["travel_m"])
            self.assertAlmostEqual(step["residual_J"], 0.)
