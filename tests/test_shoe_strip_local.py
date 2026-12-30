import unittest

import numpy as np

from benchmarks.shoe_strip_transfer import replay, rocking


class StripLedger(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = rocking()

    def test_one_square_no_exchange(self):
        fields = replay(self.rows, n=1, slope_W_KN=0., share=1., bins=2, local=True,
                        platen_K=[10., 12., 14., 13.])["local"]
        np.testing.assert_allclose(fields["platen_capacity_J_K"], np.array([2, 1, 1, 2])/60)
        for b in fields["bins"]:
            p = b["platen"]
            self.assertEqual(p["friction_J"], [0.]*4)
            self.assertEqual(p["exchange_out_J"], [0.]*4)
            # Two right triangles. Zero conductance across the shared
            # diagonal and 0.005 W/K along each boundary edge.
            T = np.array(p["end_K"])
            loss = .0005*.005*(2*T-T[[1, 0, 3, 2]]-T[[2, 3, 0, 1]])
            np.testing.assert_allclose(loss, p["conduction_out_J"], atol=1e-19)
            np.testing.assert_allclose(-loss, p["storage_J"], atol=2e-16)

    def test_both_sides(self):
        result = replay(self.rows, bins=3, local=True, platen_K=10., share=.27, slip=True)
        previous = {}
        friction = 0.
        for b, h in zip(result["local"]["bins"], result["history"]):
            exchange = 0.
            friction += b["uncovered_J"]
            for name in ("platen", "shoe"):
                side = b[name]
                if name in previous:
                    self.assertEqual(previous[name], side["start_K"])
                previous[name] = side["end_K"]
                q = np.array(side["friction_J"])
                exchange += sum(side["exchange_out_J"])
                friction += q.sum()
                self.assertAlmostEqual(sum(side["conduction_out_J"]), 0., delta=1e-19)
                np.testing.assert_allclose(q-side["exchange_out_J"]-side["conduction_out_J"],
                                           side["storage_J"], atol=1e-16)
                np.testing.assert_allclose(side["residual_J"], 0., atol=1e-16)
            self.assertAlmostEqual(exchange, 0., delta=1e-18)
            self.assertAlmostEqual(sum(b["shoe"]["exchange_out_J"]), h["shoe_out_J"], delta=1e-18)
        self.assertAlmostEqual(friction, result["work_J"], delta=1e-20)
