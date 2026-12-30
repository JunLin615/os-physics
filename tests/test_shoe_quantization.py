import unittest

from benchmarks.shoe_quantization import branches, iterate


class Coupon(unittest.TestCase):
    def test_single_rounding_stages(self):
        cold, middle, warm = [b["temperature_K"] for b in branches()]
        for stage, end in (("rise", middle), ("none", middle), ("pressure", middle),
                           ("absolute", warm), ("lower_first", cold)):
            row = iterate(1e-8, round_at=stage)
            self.assertAlmostEqual(row["final_K"], end, places=10)
            self.assertLessEqual(abs(row["history"][-1]["change_Pa"]), 1e-8)
            self.assertEqual(iterate(.01, round_at=stage)["iterations"], 1)

    def test_repelling_solution(self):
        self.assertLess(iterate(1e-10, binary=False)["iterations"], iterate(1e-10)["iterations"])
        self.assertEqual(iterate(1e-8, offset=-.01)["final_K"], 300.)
        self.assertGreater(iterate(1e-8, offset=.01)["final_K"], 316.)

    def test_signed_separation(self):
        clipped = iterate(1e-8, round_at="lower_first")
        signed = iterate(1e-8, round_at="lower_first", signed=True)
        self.assertEqual(signed["iterations"], clipped["iterations"]+1)
        self.assertEqual(signed["history"][-1]["updated_Pa"], -1.e7)
        self.assertEqual(signed["final_K"], clipped["final_K"])
        self.assertEqual(signed["first_Pa"], clipped["first_Pa"])
