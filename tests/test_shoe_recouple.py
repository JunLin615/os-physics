import unittest
from unittest.mock import patch

from benchmarks.shoe_recouple import compare, iterate


class Recouple(unittest.TestCase):
    def test_heat_moves_without_changing_total(self):
        # A scalar convergence test would stop immediately.
        first = dict(steps=[dict(nodal_J=[1., 0.])])
        second = dict(steps=[dict(nodal_J=[0., 1.])])
        with patch("benchmarks.shoe_recouple.correct", return_value=dict(steps=[])):
            result = iterate([], [], first, lambda _: second, {}, 1, .5, 1., .01, 1)
        self.assertEqual(result["status"], "unresolved")
        self.assertEqual(result["iterations"][0]["residual_l1_J"], 1.)

    def test_no_partition(self):
        run, = compare(1, level=0, n=1, seeds=[1.], share=0.)["runs"]
        self.assertEqual(run["status"], "within_source_tolerance")
        row, = run["iterations"]
        self.assertEqual(row["deposited_J"], 0.)
        self.assertEqual(row["residual_l1_J"], 0.)
        # Two original face centroids miss all sliding in this case.
        self.assertEqual(row["loss"]["dissipated_J"], 0.)
        refined, = compare(1, level=1, n=1, seeds=[1.], share=0.)["runs"]
        fine, = refined["iterations"]
        self.assertEqual(fine["deposited_J"], 0.)
        self.assertGreater(fine["loss"]["dissipated_J"], 0.)

    def test_resolved_and_retained(self):
        run, = compare(1, level=1, n=1, seeds=[0.])["runs"]
        self.assertEqual(run["status"], "within_source_tolerance")
        first, *rest = run["iterations"]
        self.assertGreater(first["residual_l1_J"], 1e-10)
        self.assertLessEqual(rest[-1]["residual_l1_J"], 1e-14)
        self.assertIn("hot_s", rest[-1])
        self.assertLessEqual(abs(rest[-1]["deposited_J"]-rest[-1]["loss"]["dissipated_J"]), 1.01e-14)
