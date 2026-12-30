from fractions import Fraction as F
import unittest
from unittest.mock import patch

from benchmarks.panel_joint_readout import joint


def case():
    t = {"a": [0., 0., 0.]}
    d = dict(observations_K={"a": 0.}, allowance_K=.0005)
    fits = [dict(lag_s=.003, wire_J_K=.002, depth_contrast=c) for c in (.49, .51)]
    def row(v):
        return [dict(lag_s=.003, off_s=.05, step_K=[v], delayed_K=[[0.], [0.]])]
    p = dict(relative=0., cap=0., lag_drift_s=0., times_s=[.01], jump_s=[[.01]]*2,
             allowance_K=.0001, endpoints=[row(0.), row(.0006)])
    record = dict(d, pulse=p, timestamp_s=.05, jitter_s=0., clock_s=.00001, fits=fits)
    return dict(d, tables_K=[[t]*2]*2), [record]*2


@patch("benchmarks.panel_joint_readout.rebuild", return_value={"a": [0., 0., 0.]})
class JointReadout(unittest.TestCase):
    def test_zero_and_positive_jitter(self, _):
        d, pulses = case()
        for t in [0., .000001]:
            r = joint(d, pulses, None, sample_s=t)
            needed = .0002+2000/41*t
            self.assertAlmostEqual(r["minimum_offset_allowance_K"][0], needed)
            b, c = map(F, r["offsets_K"])
            self.assertAlmostEqual(float(b-c), 2*needed)
            self.assertEqual(F(r["common_K"][0]), (b+c+F(.0006))/2)
        r = joint(d, pulses, .00025)
        self.assertEqual(r["minimum_fraction_allowance"], [0., 0.])
        self.assertIn("unresolved", joint(d, pulses, .0001))

    def test_stale_grid(self, _):
        d, pulses = case()
        d["tables_K"][0][0] = {"a": [1., 1., 1.]}
        with self.assertRaises(ValueError):
            joint(d, pulses, None)
