import unittest
from benchmarks.axial_common import compare, study


class Common(unittest.TestCase):
    def test_after_touch(self):
        nominal = study(64,post=True)
        self.assertEqual(nominal["snapshots"][:3],study(64)["snapshots"])
        self.assertAlmostEqual(nominal["snapshots"][-1]["compression_N"][2],52.124,delta=.002)
        self.assertGreater(nominal["max_right_flux_correction_W_m2"],1.)
        with self.assertRaises(ValueError):
            study(32,post=True,onset=True)

    def test_competing_changes(self):
        for gap,bath,active in ((0,.01,True),(4,.01,False),(-4,-.01,True)):
            ref = study(64,post=True,gap_nm=gap,bath_K=bath)
            self.assertEqual(ref["snapshots"][2]["right_overlap_nm"]>0,active)
            self.assertEqual(len(ref["right_transitions"]),1)
            self.assertEqual(ref["right_transitions"][0]["bracket_s"][1]<=7,active)

    def test_different_space(self):
        out = compare(32,[8],0,.01,rtol=1e-6)
        self.assertGreater(out["snapshots"][2]["right_overlap_nm"],0)
        self.assertLess(out["cell_runs"][8][2]["right_overlap_nm"],0)
