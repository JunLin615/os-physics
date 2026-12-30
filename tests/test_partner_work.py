import unittest

import numpy as np

from benchmarks.shoe_partner_work import sources


def square(end):
    yz = np.array([[0., 0.], [1., 0.], [0., 1.], [1., 1.]])
    shoe = np.column_stack([np.ones(4), yz])
    return [dict(yz_m=yz.tolist(), local_faces=[[0, 1, 3], [0, 3, 2]], mu=.2,
                 force_N=[0., 0., 0.], partner=dict(
                     shoe_xyz_m=shoe, platen_xyz_m=shoe+delta, kn_Pa_m=1., kt_Pa_m=1.,
                     clipped=dict(reference_m2=1.),
                     resident=dict(reentry="reset", level=0, steps=1)))
            for delta in ([-1., .1, 0.], end)]


class DistributedWork(unittest.TestCase):
    def test_opening(self):
        # Constant mismatch .1, cap .2 -> 0. The .9 covered area
        # dissipates its initial spring energy, the remainder stays outside.
        r = sources(square([0., .1, 0.]), share=.25)
        self.assertAlmostEqual(r["work_J"], .9*.1**2/2)
        self.assertAlmostEqual(r["by_end_J"]["open"], r["work_J"])
        self.assertAlmostEqual(r["mean_slip_m"], .09)
        self.assertAlmostEqual(sum(r["shoe_J"]), .25*r["work_J"])
        self.assertAlmostEqual(sum(r["platen_J"]), .75*r["work_J"])
        self.assertAlmostEqual(r["source_defect_J"], 0.)
        self.assertEqual(r["active_samples"], 0)

    def test_release_bins(self):
        r = sources(square([0., .1, 0.]), share=.25, bins=4)
        # Starts sliding halfway through unloading. Remaining stored
        # energy at three quarters is a quarter of its original value.
        for side in ("shoe", "platen"):
            actual = np.asarray(r[side+"_bins_J"])
            expected = np.outer([0., 0., .75, .25], r[side+"_J"])
            np.testing.assert_allclose(actual, expected, atol=1e-16)
        with self.assertRaises(ValueError):
            sources(square([0., .1, 0.]), bins=0)

    def test_exiting(self):
        # Unload the platen by translation beyond the entire shoe.
        # At y in (.1,1) the exit stress is min(y,.2).
        rows = square([-1., 1.2, 0.])
        r = sources(rows, share=1.)
        self.assertGreater(r["work_J"], 0.)
        self.assertAlmostEqual(r["by_end_J"]["outside"], r["work_J"])
        self.assertAlmostEqual(.2*r["mean_slip_m"], r["work_J"])
        self.assertAlmostEqual(sum(r["platen_J"]), 0.)
        self.assertGreater(r["edge_storage_J"]["exit"], 0.)
        with self.assertRaises(ValueError):
            sources(rows, share=2.)
