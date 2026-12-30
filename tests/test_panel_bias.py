import unittest

from os_physics.panel_partition import solve


class CommonBias(unittest.TestCase):
    def test_offset_and_split(self):
        case = dict(source="synthetic", shared_bias_K=[-2, 2],
                    responses_K=dict(a=[0, 1, 0], b=[0, 3, 0], hold=[0, -1, 0]),
                    observations_K=dict(a=[1, 1], b=[2, 2]))
        r = solve(**case)
        self.assertEqual(r["fractions"]["bead"], [.5, .5])
        self.assertEqual(r["bias_K"], [.5, .5])
        self.assertEqual(r["predictions_K"]["hold"], [0., 0.])
        self.assertEqual(len(r["joint_vertices"]), 2)
        case["observations_K"]["b"] = [0., 0.]
        self.assertFalse(solve(**case)["feasible"])

    def test_robust_fixed_bias(self):
        case = dict(source="synthetic", shared_bias_K=[-1, 1],
                    responses_K=dict(a=[0, 0, 0], held=[1, 1, 1]),
                    observations_K=dict(a=[-.5, .5]), response_errors_K=dict(a=[.25]*3))
        self.assertEqual(solve(**case)["bias_K"], [-.75, .75])
        r = solve(**case, require_all=True)
        self.assertEqual(r["bias_K"], [-.25, .25])
        self.assertEqual(r["predictions_K"]["held"], [.75, 1.25])
        case["shared_bias_K"] = [1, -1]
        with self.assertRaises(ValueError):
            solve(**case)
