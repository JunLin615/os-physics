import unittest

from benchmarks.contact_pointing import cooling
from benchmarks.pad_exposure import compare, fill_summary, pulse
from benchmarks.transient_contact import decay
from os_physics import solve


class ContactFill(unittest.TestCase):
    def test_one_free_dof(self):
        case = cooling(2)
        old = solve(case)["history"]
        rows = solve(dict(case, report_fill=True))["history"]
        cost = fill_summary(rows)
        self.assertEqual(cost["peak_lu_nnz"], 2)
        self.assertEqual(cost["max_fill_ratio"], 2.)
        self.assertEqual(cost["cumulative_lu_nnz"], 2 * sum(sum(h["iterations"]) for h in rows))
        for row in rows:
            entries = row.pop("newton_fill")
            self.assertEqual(len(entries), sum(row["iterations"]))
            self.assertTrue(all(e == dict(tangent_nnz=1, lower_nnz=1, upper_nnz=1)
                                for e in entries))
        self.assertEqual(rows, old)

    def test_fully_fixed(self):
        rows = solve(dict(decay(2), report_fill=True))["history"]
        self.assertEqual(fill_summary(rows),
                         dict(peak_lu_nnz=0, cumulative_lu_nnz=0, max_fill_ratio=None))
        with self.assertRaisesRegex(ValueError, "report_fill"):
            solve(dict(decay(2), report_fill="false"))

    def test_exposure(self):
        row = compare(dict(pulse("outer", 1, 4), report_fill=True))
        self.assertGreater(row["peak_lu_nnz"], row["dofs"])
        self.assertGreater(row["max_fill_ratio"], 1.)
        self.assertLessEqual(row["cumulative_lu_nnz"], row["peak_lu_nnz"] * row["newton_lu"])
