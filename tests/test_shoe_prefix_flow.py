import unittest

from benchmarks.shoe_prefix_flow import selected
from benchmarks.shoe_unmatched import audit


class PrefixFlow(unittest.TestCase):
    def test_earlier_stroke_once(self):
        rows = [dict(shoe_yz_m=[0, 0], piece=i, shoe_J=1, platen_J=1) for i in range(3)]
        links = [dict(r, link=dict(last=r["piece"])) for r in rows]
        budget = dict(union_J=[6., 6.], records=[dict(shoe_yz_m=[0, 0], intervals=[[0, 1], [1, 2]])])
        data = dict(budgets=dict(rounded=budget), linked=dict(records=links))
        self.assertEqual(selected(1, rows, data, "rounded"), {(1, 0), (1, 1), (1, 2)})
        budget["union_J"] = [8., 8.]
        with self.assertRaises(ArithmeticError):
            selected(1, rows, data, "rounded")

    def test_side_aware_flags(self):
        row = dict(piece=0, fraction=[0, 1], nodes=[0], bary=[[1, 0, 0]], status="above",
                   source_bin=0, shoe_yz_m=[0, 0], shoe_J=2, platen_J=0, rate=[(0, 1, 2, 2)])
        args = [row], [dict(row, shoe_J=1)], 0, 0
        self.assertEqual(audit(*args)["involved_J"], [1, 1])
        self.assertEqual(audit(*args, flagged_ids=set())["involved_J"], [0, 0])
        for i in (0, 1):
            result = audit(*args, flagged_ids={(i, 0)})
            self.assertEqual(result["matched_J"], [1, 1])
            self.assertEqual(result["flagged_unmatched_J"][0], [1-i, 1-i])
        with self.assertRaises(ValueError):
            audit(*args, flagged_ids={(1, 1)})
