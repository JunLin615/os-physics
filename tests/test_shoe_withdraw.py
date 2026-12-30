import unittest

from benchmarks.shoe_withdraw import compare, replay


class Withdrawal(unittest.TestCase):
    def test_stationary_ramp(self):
        # Unit stiffness and area. Hold the displacement and halve
        # the pressure per half step until the spring is relaxed.
        patch = dict(mu=1., kn_Pa_m=1., kt_Pa_m=1.)
        states = [dict(effective_gap_m=[-p], pair_offset_m=[[0., 0., 0.]],
                       shear_Pa=[[0., p, 0.]], resultants=[dict(pair_audit=dict(exceeded=False))])
                  for p in (1., 0.)]
        for k in (1, 2, 7):
            r = replay(states, [1.], patch, k)
            self.assertEqual(r["work_J"], 0.)
            self.assertAlmostEqual(r["storage_change_J"], -.5)
            self.assertAlmostEqual(r["penalty_J"], .5/k)
            self.assertAlmostEqual(r["loss_J"], .5-.5/k)
            self.assertAlmostEqual(r["residual_J"], 0.)
        states[1]["resultants"][0]["pair_audit"]["exceeded"] = True
        with self.assertRaisesRegex(ValueError, "material pair"):
            replay(states, [1.], patch, 4)

    def test_history_held(self):
        a, b = [compare(n, 1, 0, preload=2) for n in (1, 3)]
        self.assertEqual(a["initial_stored_J"], b["initial_stored_J"])
        self.assertEqual(a["replay"][0]["loss_J"], 0.)
        self.assertGreater(a["replay"][-1]["loss_J"], 0.)
        for r in (a, b):
            self.assertEqual(r["start_s"], .0025)
            self.assertEqual(r["end_s"], .00375)
            self.assertEqual(r["final_closed_m2"], 0.)
            for s in r["replay"]:
                self.assertLess(abs(s["residual_J"]), 1e-18)
