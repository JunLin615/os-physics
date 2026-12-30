import unittest

import numpy as np

from benchmarks.shoe_stroke_history import centroids, compare, history


class StrokeHistory(unittest.TestCase):
    def test_reversal(self):
        row = history([[1.]]*3, [1.], [0., 3., 0.], [0., 1., 2.], mu=1., kt_Pa_m=1.)
        a, b = row["steps"]
        self.assertAlmostEqual(a["work_J"], 2.5)
        self.assertAlmostEqual(b["work_J"], 1.)
        self.assertAlmostEqual(row["dissipated_J"], 3.)
        self.assertAlmostEqual(row["sliding_m2_s"], 1.)
        self.assertAlmostEqual(b["stored_J"], .5)
        self.assertAlmostEqual(b["reaction_N"], 1.)

    def test_separation_and_recontact(self):
        # Load to the cap, then unload at fixed position. New contact
        # starts midway along the last step, so only half its motion counts.
        row = history([[1.], [1.], [-1.], [1.]], [1.], [0., 1., 1., 2.],
                      [0., 1., 2., 3.], mu=1., kt_Pa_m=1.)
        _, release, reload = row["steps"]
        self.assertAlmostEqual(release["dissipated_J"], .5)
        self.assertAlmostEqual(release["work_J"], 0.)
        self.assertAlmostEqual(reload["stored_J"], .125)
        self.assertAlmostEqual(row["sliding_m2_s"], .5)

    def test_affine_subdivision(self):
        p = np.array([[1., -1., 4.], [2., 2., -1.], [.5, 4., 1.]])
        x = np.array([0., 3., -2.])
        def run(n):
            t = np.linspace(0., 2., 2*n+1)
            def refine(y):
                return np.interp(t, [0., 1., 2.], y)
            return history(np.array([refine(c) for c in p.T]).T, [1., 2., 3.],
                           refine(x), t, mu=1., kt_Pa_m=2.)
        a, b = run(1), run(31)
        for key in ("dissipated_J", "sliding_m2_s"):
            self.assertAlmostEqual(a[key], b[key])
        self.assertLess(b["max_abs_residual_J"], 1e-13)

    def test_centroids(self):
        xyz = np.array([[0., 0., 0.], [0., 1., 0.], [0., 0., 2.]])
        p = np.array([[1., 2., 3.], [4., 7., 9.]])
        q, area = centroids(xyz, np.array([[0, 1, 2]]), p, 3)
        np.testing.assert_allclose(q@area, p.mean(axis=1))
        self.assertEqual(q.shape, (2, 64))

    def test_heater(self):
        row = compare(1, samples=[1, 2], levels=[0, 2])
        self.assertEqual(len(row["holds"]), 5)
        self.assertIn("unresolved_s", row["holds"][0]["hot"])
        self.assertLess(row["trials"][1]["rules"][1]["max_abs_residual_J"], 1e-17)
        self.assertIn("unresolved", compare(1, capacity=0.))
