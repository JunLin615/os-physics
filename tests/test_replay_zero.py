from fractions import Fraction as Q
import unittest

from benchmarks.replay_zero import rotation, balance, slope_covariance, survey


class ExactControls(unittest.TestCase):
    def test_triangle(self):
        nodes = [[1, 2, 3], [1, 3, 3], [1, 2, 4]]
        # Translation plus spin (2,3,-1) in an offset plane.
        values = [[4, 5, 6], [5, 5, 8], [7, 3, 6]]
        self.assertEqual(rotation(nodes, values), [2, 3, -1])
        self.assertEqual(rotation(nodes, nodes), [0, 0, 0])
        with self.assertRaises(ValueError):
            rotation([nodes[0]]*3, values)

    def test_ledger(self):
        row = balance(dict(exported_J=[1e16], bath_loss_J=[1.],
                           liquid_storage_J=[-1e16], wall_storage_J=[0.],
                           heater_J=[0.], imbalance_J=[0.]), 0)
        self.assertEqual(row["ledger_J"], 1.)
        self.assertEqual(row["reported_J"], 0.)

    def test_plane(self):
        case = survey()
        v = Q(1, 36*10**12)
        self.assertEqual(slope_covariance(case), [[v, 0], [0, v]])
        case["shared_m"]["reference"]["NW"] *= 2
        with self.assertRaises(ValueError):
            slope_covariance(case)
