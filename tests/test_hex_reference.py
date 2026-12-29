from importlib.util import find_spec
import unittest


@unittest.skipUnless(find_spec("skfem"), "optional independent scikit-fem check")
class HexReference(unittest.TestCase):
    def test_uniform_and_dark(self):
        from benchmarks.hex_reference import reference
        points = [[(i+.5)*5e-8,(j+.5)*5e-8,0] for j in range(8) for i in range(32)]
        for power in (0., .001):
            heat = dict(points_m=points, power_W=[power/256]*256, total_W=power)
            out = reference(heat,4,2,2)
            self.assertAlmostEqual(out["end_mean_K"], 300+power*1.6e-6/(2*150*.4e-6*.2e-6))
            if power == 0:
                self.assertAlmostEqual(out["tilt_y_rad"], 0., places=12)

    def test_distributed_support_limits(self):
        from benchmarks.hex_reference import sweep
        points = [[(i+.5)*5e-8,(j+.5)*5e-8,0] for j in range(8) for i in range(32)]
        heat = dict(points_m=points, power_W=[.001/256]*256, total_W=.001)
        rows = list(sweep(heat, 4, 2, 2, [(0., None), (.2, 0.), (.2, 1.3e18),
                                          (.2, 1.3e25), (.2, None)], root_splits=2))
        self.assertEqual(rows[0]["tilt_y_rad"], rows[1]["tilt_y_rad"])
        self.assertAlmostEqual(rows[-2]["tilt_y_rad"], rows[-1]["tilt_y_rad"], delta=1e-10)
        for left, right in zip(rows[1:], rows[2:]):
            # Adding a nonnegative surface stiffness decreases f.T K^-1 f.
            self.assertGreater(left["load_work_J"], right["load_work_J"])
            self.assertEqual(left["peak_K"], right["peak_K"])
        for invalid in ((.1, 1.), (.2, -1.), (.2, float("nan"))):
            with self.assertRaises(ValueError):
                next(sweep(heat, 4, 2, 2, [invalid], root_splits=2))
