import unittest
from fractions import Fraction as Q

from benchmarks.shoe_partner_contrast import compare, split


def report(seed,final):
    def step(x):
        sample = dict(shoe_source_J=x,platen_source_J=0,storage_J=x,
                      shoe_mean_K=x,shoe_change_y_K=-x,platen_mean_K=0,platen_change_y_K=0)
        return dict(pulse_history=[sample],pair_exceeded=[False,True],pieces=2,
                    missing=0,over_capacity=1,updated_N=[0,1],update_K=1,
                    storage_error_J=0,outflow_defect_J=0,work_J=x,out_J=0)
    return dict(inputs=dict(segment_pulses=True,plane=1),reentry="reset",
                weighted=True,cap_chord=False,history=[step(final)],baseline=step(seed),
                converged=False,tolerance_N=.1,tolerance_K=.1)


class Contrast(unittest.TestCase):
    def test_signed(self):
        a,b = report(1,2),report(2,1)
        b["inputs"]["midpoint"] = True
        result = compare(a,b)
        self.assertEqual(result["legs"][0]["shoe_change_y_K"],
                         dict(seed=-1,rebalance=2,final=1))
        self.assertFalse(result["trial"]["converged"])
        self.assertEqual(result["trial"]["final"]["over_capacity"],1)
        self.assertEqual(result["work_J"],dict(seed=1,rebalance=-2,final=-1))
        self.assertEqual(split(0.,1.,1e-30,1.)["rebalance"],-Q(1e-30))

    def test_incompatible(self):
        a,b = report(1,2),report(1,2)
        b["inputs"]["plane"] = 2
        with self.assertRaises(ValueError):
            compare(a,b)
        with self.assertRaises(ValueError):
            compare(a,dict(a,weighted=False))
        with self.assertRaises(ValueError):
            split(0,False,0,1)

    def test_no_ordinal_matching(self):
        from benchmarks.shoe_partner_contrast import transitions
        def sample(i,x=0):
            return dict(piece=i,source_bin=0,allocation_bin=0,shoe_yz_m=[x,0],nodes=[0,1,3],
                        fraction=[0,1],original="over",active_over=True,full_over=True,
                        over_after_work_rounding=False,over_after_cumulative_rounding=False)
        left = [sample(0),sample(1,1),sample(2,2),sample(3,2)]
        right = [sample(0,2),dict(sample(1),full_over=False),
                 dict(sample(2,1),fraction=[1e-30,1])]
        result = transitions(left,right)
        self.assertEqual(result["matched"],1)
        self.assertEqual(result["unmatched_reference"],[1,2,3])
        self.assertEqual(result["unmatched_trial"],[0,2])
        self.assertEqual(result["changes"]["full_over"],
                         [dict(reference_piece=0,trial_piece=1,before=True,after=False)])
