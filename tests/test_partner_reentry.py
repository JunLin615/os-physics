import unittest

import numpy as np

from benchmarks.shoe_partner_reentry import crossing, study, witness


class Reentry(unittest.TestCase):
    def test_rigid_translation(self):
        yz = np.array([[0., 0.], [1., 0.], [0., 1.], [1., 1.]])
        a = np.column_stack([np.ones(4), yz])
        rows = [dict(yz_m=yz, local_faces=[[0, 1, 3], [0, 3, 2]], mu=.2,
                     partner=dict(kn_Pa_m=1., kt_Pa_m=10., shoe_xyz_m=a,
                                  platen_xyz_m=a+[-1., shift, 0.])) for shift in (0., .2, 0.)]
        r = witness(rows, [.1, .5])
        self.assertAlmostEqual(r["exit_fraction"], .5)
        self.assertAlmostEqual(r["reentry_fraction"], .5)
        self.assertAlmostEqual(r["exit_storage_J_m2"], .002)
        # The carried spring must first unload before reverse yielding.
        for name, travel in (("reset", .08), ("carried", .06)):
            state = r["cases"][name]
            np.testing.assert_allclose(state["end_Pa"], [-.2, 0.], atol=1e-14)
            self.assertAlmostEqual(state["return_work_J_m2"], .2*travel)
        with self.assertRaises(ValueError):
            witness(rows, [.3, .5])

    def test_missing_history_cannot_span_failure(self):
        r = study(crossing(), 2, 0)
        self.assertGreater(r["actual_excess_N"], r["max_history_difference_N"])
        self.assertAlmostEqual(r["cap_overestimate_N"]-r["sampled_unused_N"],
                               r["actual_excess_N"])
        self.assertLess(abs(r["sampled_unused_N"]), 1e-6)
