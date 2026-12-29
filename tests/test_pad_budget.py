import unittest
from benchmarks.pad_budget import study, envelope


class PadBudget(unittest.TestCase):
    def test_second_power(self):
        inner = study("inner", n=1, count=4)
        base, thick, time = inner["rows"][:3]
        self.assertAlmostEqual(time["deposited_rad"]-base["deposited_rad"],
                               time["step_shift_rad"]+time["shutter_shift_rad"], places=16)
        self.assertLess(thick["deposited_rad"]*base["deposited_rad"], 0.)
        self.assertGreater(thick["peak_lu_nnz"], base["peak_lu_nnz"])
        with self.assertRaisesRegex(ValueError, "second"):
            study("outer", watts=.5)

    def test_ambiguous(self):
        a = dict(pad="inner", n=2, count=8, tolerance_K=1e-10, watts=.25, training_W=.5,
                 rows=[dict(external_rad=-1., deposited_rad=2.)])
        b = dict(a, pad="outer", rows=[dict(external_rad=-2., deposited_rad=-3.)])
        result = envelope(a, b)
        self.assertEqual(result["smaller_sampled"], "unresolved")
        self.assertTrue(result["inner_spans_zero"])
        self.assertFalse(result["outer_spans_zero"])
        b["rows"][0]["external_rad"] = -2.1
        self.assertEqual(envelope(a, b)["smaller_sampled"], "inner")
        with self.assertRaisesRegex(ValueError, "same study"):
            envelope(a, dict(b, watts=.3))
