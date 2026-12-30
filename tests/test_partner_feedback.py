import copy
import unittest

import numpy as np

from benchmarks.shoe_partner_feedback import cycle, stroke


class MechanicalStart(unittest.TestCase):
    def test_motion_seed_is_not_shear_history(self):
        options = dict(platen=dict(E_Pa=7e9), entry=True, ramp=True,
                       force_fronts=[[-.001, .999, -1.001, -.001]], level=0,
                       sample_normal=True, repartner=True, clip_partner=True)
        shifts = [0., .5e-6, 0.]
        rows = stroke(shifts, **options)
        seed = copy.deepcopy(rows)
        for r in seed:
            # Only the nodal displacements can enter the next pass.
            del r["partner"], r["shear"], r["force_N"]
        replay = stroke(shifts, initial_motion=seed, **options)
        for a, b in zip(rows, replay):
            self.assertEqual(b["iterations"], 0)
            np.testing.assert_allclose(b["force_N"], a["force_N"], atol=1e-13)
        seed[0]["platen"]["face_m"][0][0] = np.nan
        with self.assertRaises(ValueError):
            stroke(shifts, initial_motion=seed, **options)

    def test_reject_invalid_inputs(self):
        for kw in (dict(iterations=0), dict(share=-1.), dict(tolerance_K=0.)):
            with self.assertRaises(ValueError):
                cycle(**kw)
