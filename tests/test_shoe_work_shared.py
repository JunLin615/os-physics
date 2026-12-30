from fractions import Fraction as Q
import unittest

from benchmarks.shoe_work_shared import capacity, disk


def piece(i, a=0, b=1, **options):
    row = dict(piece=i, fraction=[a, b], nodes=[0, 1, 2],
               bary=[[1, 0, 0], [0, 0, 0], [0, 0, 0]], status="within",
               source_bin=0, shoe_yz_m=[0, 0], shoe_J=b-a, platen_J=0,
               rate=[(a, b, 1, 1)])
    return dict(row, **options)


class Shared(unittest.TestCase):
    def test_same_half_competes_on_either_side(self):
        full = [piece(1)]
        halves = [piece(i, 0, .5) for i in (1, 2)]
        for side in (0, 1):
            result = capacity(*((full, halves) if not side else (halves, full)), 0, 0)
            self.assertEqual(result["pair_upper_J"], 1)
            self.assertEqual(result["shared_upper_J"], .5)
            self.assertEqual(result["tightening_lower_J"], .5)
            self.assertEqual(result["missing_time_capacity_J"][side], .5)
            self.assertEqual(result["missing_time_capacity_J"][1-side], 0)
            self.assertEqual(result["counts"]["competing_slots"], 1)

    def test_complementary_halves_and_flags(self):
        out = capacity([piece(1)], [piece(1, 0, .5), piece(2, .5, 1, status="above")], 0, 0)
        self.assertEqual(out["shared_upper_J"], 1)
        self.assertEqual(out["flagged_at_optimum_lower_J"], .5)
        self.assertEqual(out["missing_time_capacity_J"], [0, 0])

    def test_energy_and_group_limits(self):
        left = [piece(1, shoe_J=.25), piece(2, source_bin=1)]
        right = [piece(1, 0, .5), piece(2, .5, 1)]
        out = capacity(left, right, 0, 0)
        self.assertEqual(out["shared_upper_J"], .25)
        self.assertEqual(out["unmatched_lower_J"], [1, .75])
        self.assertEqual(out["missing_time_capacity_J"], [1, 0])

    def test_pair_crossing_and_ramp(self):
        left = [piece(1, rate=[(0, 1, 0, 2)])]
        right = [piece(1, rate=[(0, 1, 2, 0)])]
        self.assertEqual(capacity(left, right, 0, 0)["shared_upper_J"], .5)
        out = capacity(left, [piece(i, 0, .5) for i in (1, 2)], 0, 0)
        self.assertEqual(out["shared_upper_J"], .25)
        self.assertEqual(out["missing_time_capacity_J"], [.75, 0])

    def test_missing_capacity_is_not_missing_work(self):
        out = capacity([piece(1, shoe_J=.25), piece(2, shoe_J=1.5)],
                       [piece(1, 0, .5)], 0, 0)
        self.assertEqual(out["missing_time_capacity_J"], [1, 0])
        self.assertEqual(out["rate_deficit_lower_J"], [.5, 0])
        self.assertEqual(out["extra_time_deficit_lower_J"], [.5, 0])

    def test_material_cut(self):
        moving = piece(1, bary=[[1, -1, 0], [0, 1, 0], [0, 0, 0]])
        tolerance = Q(.01)/2
        for depth, expected in ((0, 1), (1, .5)):
            out = capacity([moving], [piece(1), piece(2)], tolerance, depth)
            self.assertEqual(out["shared_upper_J"], expected)
            self.assertEqual(out["counts"]["unresolved"], 2 if not depth else 0)
            self.assertEqual(out["missing_time_capacity_J"], [0, 0])

    def test_off_disk(self):
        def classify(y):
            return disk(dict(chord=dict(initial_Pa=[-1., y], cap_Pa=[1., 1.])))
        self.assertEqual(classify(0), "inside")
        self.assertEqual(classify(1e-10), "unresolved")
        self.assertEqual(classify(1e-7), "excluded")

    def test_bad_data(self):
        for rows in ([piece(1), piece(1)], [piece(1, rate=[(0, .75, 1, 1), (.5, 1, 1, 1)])],
                     [piece(1, rate=[(0, 1, -1, 1)])], [piece(1, 0, 0)]):
            with self.assertRaises(ValueError):
                capacity(rows, [], 0, 0)
