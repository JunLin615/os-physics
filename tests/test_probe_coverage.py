import unittest
import numpy as np

from os_physics.probe_coverage import evaluate, predict
from benchmarks.probe_coverage import experiment, library


class CommonBias(unittest.TestCase):
    def test_shared_reference_covariance(self):
        pred = predict([[4., 6.]], [[[1., 1.]]], [0.], 2.,
                       reference_K=[1.], reference_sigma_K=3.)
        # Var(contrast)=8, Var(average minus reference)=2+9
        self.assertAlmostEqual(pred["score"].item(), 4/8+9/11)
        self.assertEqual(pred["dof"], 3)
        self.assertAlmostEqual(pred["upper_K"].item()**2/8+pred["score"].item(),
                               pred["cutoff"])

    def test_disconnected_and_empty(self):
        pred = predict([[[5, 5]], [[2, 4]], [[6, 6]]],
                       [[[0, 0]], [[1, 1]]], [-1, 1], .02)
        result = evaluate(pred, [0, 1, 1])
        self.assertEqual(result["covered"].tolist(), [False, False, True])
        self.assertEqual(result["empty"].tolist(), [False, True, False])
        self.assertEqual(pred["dof"], 2)

    def test_bad_data(self):
        for kwargs in (dict(reference_K=[1]), dict(coverage=1),
                       dict(reference_K=[0, 1], reference_sigma_K=.1)):
            with self.assertRaises(ValueError):
                predict([[1, 1]], [[[1, 1]]], [0], .1, **kwargs)

    def test_known_loading_range(self):
        report = experiment(*library(True), runs=512)
        self.assertAlmostEqual(report["true_difference_K"], -2.628549, places=5)
        for row in report["rows"]:
            self.assertEqual(row["retained_per_branch"][1], 0)
            self.assertGreater(row["covered"], 455)

    def test_union_and_empty(self):
        from os_physics.project import run
        args = dict(training_K=[[[1, 1]], [[1, 4]]], library_K=[[[1, 1]]]*3,
                    future_difference_K=[1., -1., -.99], sigma_K=.02,
                    measured_difference_K=[0., 1.])
        a, b = run(args, "probe_intervals")["runs"]
        self.assertEqual([r["candidates"] for r in a["components"]], [[1, 2], [0]])
        self.assertFalse(a["covered"])
        self.assertLess(a["length_K"], .4)
        self.assertEqual(b, dict(components=[], empty=True, length_K=0, covered=False, hits=[]))
