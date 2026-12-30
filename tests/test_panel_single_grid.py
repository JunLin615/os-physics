from fractions import Fraction as F
import unittest

from benchmarks.panel_single_grid import fit_samples, study
from test_panel_axis_response import pulses


class SingleGrid(unittest.TestCase):
    def test_offsets_and_shared_temperature(self):
        p = dict(times_s=[1, 2], relative=0., cap=0., allowance_K=.00025)
        record = dict(pulse=p, allowance_K=.00025, observations_K={"a": 0})
        rows = [dict(hypothesis=i, table={"a": [0]*3},
                     terms=[(i*F(1, 2048), 0), (i*F(1, 1024), 0)]) for i in range(2)]
        # The offset difference costs half as much per thermometer.
        # Equal calibration and pulse errors give the minimax temperature.
        fit = fit_samples(record, rows, [1])
        self.assertTrue(fit["common"])
        self.assertEqual(list(map(F, fit["offsets_K"])), [F(1, 8192), -F(1, 8192)])
        self.assertEqual(F(fit["readings"][0]["common_K"]), F(1, 4096))
        self.assertEqual(fit["extra_K"], [1/8192-.00025]*2)
        # The second sample saturates the two 150 µK offset allowances.
        full = fit_samples(record, rows, [1, 2])
        self.assertFalse(full["common"])
        self.assertAlmostEqual(full["extra_K"][0], 1/2048-.00015-.00025)
        self.assertNotIn("readings", full)

    def test_sub_nanokelvin_difference(self):
        p = dict(times_s=[1], relative=0., cap=0., allowance_K=.00025)
        record = dict(pulse=p, allowance_K=.00025, observations_K={"a": 0})
        rows = [dict(hypothesis=i, table={"a": [0]*3}, terms=[(i*(F(1, 2048)+e), 0)])
                for i in range(2) for e in (0, F(1, 2**35))]
        fit = fit_samples(record, rows, [1])
        self.assertEqual(fit["extra_K"], [1/8192+2**-37-.00025]*2)
        self.assertEqual(len(fit["readings"][0]["predictions_K"]), 4)

    def test_single_model_cannot_claim_overlap(self):
        p = dict(times_s=[1], relative=0., cap=0., allowance_K=.00025)
        record = dict(pulse=p, allowance_K=.00025, observations_K={"a": 0})
        with self.assertRaises(ValueError):
            fit_samples(record, [dict(hypothesis=0, table={"a": [0]*3}, terms=[(0, 0)])], [1])

    def test_invalid_grids_or_incomplete_pulse(self):
        record = pulses()[0]
        record["pulse"]["times_s"] = [.01, .02, .055, .06, .1]
        record["fits"][1]["ny"] += 1
        with self.assertRaises(ValueError):
            study(record)
        del record["pulse"]
        self.assertIn("unresolved", study(record))
