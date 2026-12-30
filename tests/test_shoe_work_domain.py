import unittest
from fractions import Fraction as Q

from benchmarks.shoe_work_domain import bounds, overlay


def record(i, a, b, mass=1, nodes=(0, 1, 2)):
    return dict(piece=i, source_bin=1, shoe_yz_m=[0, 0], fraction=[a, b],
                shoe_J=mass/2, platen_J=mass/2, nodes=nodes)


class CommonWork(unittest.TestCase):
    def test_split_and_changed_face(self):
        a = record(0, 0, 1, 2)
        b = [record(1, 0, .5), record(0, .5, 1, nodes=(1, 2, 3))]
        result = overlay([a], b, 2, 1)
        self.assertEqual(result["delta_J"], 0)
        self.assertEqual(result["sum_abs_group_J"], 0)
        self.assertEqual(result["counts"], dict(point_pieces=0, same_nodes=1, changed_nodes=1))
        group = result["groups"][0]
        self.assertEqual(group["fraction"], [0, .5, 1])
        # Earliest trial 1 + 1.5 ms vs latest reference 2 * 2 ms.
        self.assertEqual(result["moment_J_s"], [-.0015, .0015])
        self.assertEqual(group["after_cut_J_s"], [[-.0015, .0015], [-.001, .0005], [0, 0]])

    def test_ambiguous_and_point(self):
        a = [record(0, 0, .5), record(1, 0, .25)]
        b = [record(1, .75, 1), record(2, .5, .5)]
        result = overlay(a, b, 4, 2)
        self.assertEqual(result["counts"], dict(multiple=1, reference_only=1,
                                                trial_only=1, point_pieces=1))
        self.assertEqual(result["groups"][0]["point_pieces"], [[], [2]])
        self.assertGreater(result["moment_J_s"][0], 0)

    def test_shared_mass_signed_readout(self):
        # A single heat packet cannot simultaneously occupy both endpoints.
        piece = (0, {}, 0, 1, Q(-3))
        self.assertEqual(bounds([piece], {0: -2, .5: 5, 1: -4}), [-15, 12])
        self.assertEqual(overlay([], [], 2, 2)["moment_J_s"], [0, 0])

    def test_invalid(self):
        a = record(0, 0, 1)
        for rows in ([a, a], [record(0, .5, .25)], [record(0, 0, 1, -1)]):
            with self.assertRaises(ValueError):
                overlay(rows, [], 2, 1)
