from fractions import Fraction as Q
import unittest

from benchmarks.stop_crossing import model
from os_physics import solve
from os_physics._impulse_center import average_weights, barycentric, centroid


class ImpulseCenter(unittest.TestCase):
    def test_nonuniform_ramp(self):
        # p=t*x² on the unit right triangle. Time mean 1/2, area mean
        # x²=1/6, weighted means x=3/5 and y=1/5.
        base = dict(approach_m=[0]*6, gap_m=0, spring_N_m=12, node_error_m=0, gap_error_m=0)
        last = dict(base, approach_m=[0, 1, 0, Q(1, 4), 0, Q(1, 4)])
        values = average_weights(base, last, 2, 0)
        self.assertEqual(values, [[Q(1, 5)]*2, [Q(3, 5)]*2, [Q(1, 5)]*2])
        xyz = [(0, 0, -3), (1, 0, -3), (0, 1, -3)]
        self.assertEqual(centroid(dict(zip(xyz, values)), [1, 1]),
                         [[Q(3, 5)]*2, [Q(1, 5)]*2, [-3]*2])

    def test_moving_center(self):
        import numpy as np
        from os_physics._pressure import impulse

        # Compression 1 at the start, x at the end. The centroid of
        # integrated pressure differs from averaging the two centers.
        xyz = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
        stop = dict(faces=[[0, 1, 2]], gap_m=0., stiffness_N_m3=2.)
        rows = [dict(index=i, structure=dict(displacement_m=[[0., 0., z] for z in values]))
                for i, values in enumerate(([1., 1., 1.], [0., 1., 0.]))]
        settings = dict(normal=[0., 0., 1.], depth=0, gap_error_m=0., node_error_m=0.)
        out = impulse(stop, xyz, dict(times_s=[0, 1], snapshots=rows), settings, 1, center=True)
        lo, hi = out["impulse_center_m"][0]
        self.assertLess(lo, 3/8)
        self.assertGreater(hi, 3/8)
        self.assertLess(hi, (1/3+1/2)/2)

    def test_total_constraint(self):
        weights = {(-2, 0, 0): (0, 1), (3, 0, 0): (0, 2), (5, 0, 0): (0, 1)}
        self.assertIsNone(centroid(weights, (0, 4)))
        self.assertEqual(centroid(weights, (3, 4))[0], [Q(4, 3), Q(11, 3)])

    def test_gap_and_nodal_errors(self):
        # True P2 penetration x-1/2. The positive triangle occupies
        # one quarter, mean penetration there is 1/6. Its pressure
        # centroid is at x=3/4, y=1/8.
        x = [0, 1, 0, Q(1, 2), 0, Q(1, 2)]
        true = [Q(1, 192), Q(1, 32), Q(1, 192)]
        self.assertEqual(barycentric(x, Q(1, 2), 1, 0, 0), [[v]*2 for v in true])
        uncertain = barycentric(x, Q(1, 2), 2, Q(1, 100), Q(1, 200))
        for (a, b), target in zip(uncertain, true):
            self.assertLess(a, target)
            self.assertGreater(b, target)

    def test_parts_history(self):
        case = model()
        settings = dict(depth=1, time_panels=4, impulse_center=True)
        case["pressure_checks"] = {"right": settings}
        def history():
            return solve(case)["anchors"]["right"]["pressure_check"]["history"]
        self.assertIsNone(history()["impulse_center_m"])
        case["thermal"]["snapshot_indices"] = [1, 0, 2]
        data = history()
        for row in [data, *data["intervals"]]:
            for (lo, hi), exact in zip(row["impulse_center_m"], (.02, .005, .005)):
                self.assertLessEqual(lo, exact)
                self.assertGreaterEqual(hi, exact)
                self.assertLess(hi-lo, .00011)
        settings["impulse_center"] = False
        self.assertEqual(history()["impulse_N_s"], data["impulse_N_s"])
        settings["impulse_center"] = 1
        with self.assertRaises(ValueError):
            history()
