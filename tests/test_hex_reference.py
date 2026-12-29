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
