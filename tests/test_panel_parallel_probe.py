from fractions import Fraction as F
import unittest
from unittest.mock import patch

from benchmarks.panel_parallel_probe import average, envelope, parallel, shared, study
from test_panel_axis_response import pulses


class ParallelProbe(unittest.TestCase):
    def test_exact_mean(self):
        self.assertEqual(average([1., 2.], [2., 4.]), [F(3, 2), 3])
        with self.assertRaises(ValueError):
            average([0.], [])

    @patch("benchmarks.panel_parallel_probe.models")
    def test_unequal_weight_keeps_mean_and_refits_columns(self, models):
        def quadratic(record, both):
            lag = record["fits"][0]["lag_s"]
            y = F(lag)**2
            return {}, [dict(hypothesis=0, method="square", table={"c": [1, y, 2*y]},
                             terms=[(y, 3*y)], timing=dict(lag_s=lag, jump_s=.009, cutoff_s=.05))]
        models.side_effect = quadratic
        record = pulses()[0]
        for w in (0., .25, .75, 1.):
            row = parallel(record, .001, False, w)[1][0]
            a, b = row["calibration_lags_s"]
            self.assertAlmostEqual(b-a, .002)
            self.assertAlmostEqual(w*a+(1-w)*b, .003)
            value = F(w)*F(a)**2+(1-F(w))*F(b)**2
            self.assertEqual(row["table"]["c"], [1, value, 2*value])
            self.assertEqual(row["terms"], [[value, 3*value]])
        for w in (-.01, 1.01, float("nan")):
            with self.assertRaises(ValueError):
                parallel(record, .001, False, w)
        with self.assertRaises(ValueError):
            parallel(record, .002, False, .25)

    def test_one_spacing_for_both_experiments(self):
        record = pulses()[0]
        record["pulse"]["times_s"] = [.02, .06, .1]
        for fit in record["fits"]:
            fit.update(ny=4, nz=4)
        _, rows = parallel(record, .001, True)
        self.assertEqual(len(rows), 4)
        for row in rows:
            self.assertEqual(row["calibration_lags_s"], [.002, .004])
            for first, second in zip(row["calibration_lags_s"], row["pulse_lags_s"]):
                self.assertAlmostEqual(second-first, .00001*(1-2*row["hypothesis"]))
            self.assertEqual(len(row["terms"]), 3)
        with self.assertRaises(ValueError):
            study(record, .003)

    @patch("benchmarks.panel_parallel_probe.clock")
    @patch("benchmarks.panel_parallel_probe.rebuild", return_value={"t": [1., 2.]})
    @patch("benchmarks.panel_parallel_probe._mixed_table", return_value={"t": [1., 2.]})
    def test_column_and_pulse_debits(self, mixed, rebuild, clock):
        record = pulses()[0]
        clock.return_value = dict(remaining_K=[1.e-6]*2,
                                  nominal=dict(pulse_support=[(.1, 0, 1, "1/4")]))
        zero = envelope(record, 0.)
        self.assertEqual(zero["remaining_K"], [1.e-6]*2)
        result = envelope(record, 9.8e-6)
        self.assertGreater(result["pulse_cost_K"][0], 0)
        self.assertGreater(result["calibration_cost_K"][0], 0)
        self.assertFalse(result["conditionally_separated"])
        mixed.side_effect = ArithmeticError("unresolved column")
        self.assertIn("unresolved", envelope(record))
        with self.assertRaises(ValueError):
            envelope(record, .003)

    @patch("benchmarks.panel_parallel_probe.parallel")
    def test_shared_offsets_conflict_despite_separate_witnesses(self, parallel):
        records = pulses()[:2]
        for r in records:
            r["observations_K"] = {"switch": 0.}
        def block(r, spacing, both, weight):
            ny = r["fits"][0]["ny"]
            y = F(1 if ny == 64 else -1, 2048)
            return dict(ny=ny), [dict(hypothesis=i, table={"switch": [y]*3},
                                      terms=[(y, 0)]*3) for i in range(2)]
        parallel.side_effect = block
        out = shared(records)
        self.assertTrue(all(f["common"] for f in out["individual"]))
        self.assertFalse(out["joint"]["common"])
        self.assertEqual(out["joint"]["extra_K"], [1/2048-.00025]*2)
        self.assertEqual([r["grid_index"] for r in out["models"]], [0, 0, 1, 1])
        with self.assertRaises(ValueError):
            shared([records[0]]*2)
        parallel.side_effect = [block(records[0], 0, False, .5), ArithmeticError("bad grid")]
        failed = shared(records)
        self.assertEqual(failed["failed_index"], 1)
        self.assertNotIn("joint", failed)
        self.assertEqual(len(failed["individual"]), 1)

    def test_shared_rejects_confounded_comparisons(self):
        for select, key in ((lambda r: r, "clock_s"), (lambda r: r["pulse"], "lag_drift_s"),
                            (lambda r: r["fits"][1], "lag_s")):
            records = pulses()[:2]
            select(records[1])[key] *= 2
            with self.assertRaises(ValueError):
                shared(records)
