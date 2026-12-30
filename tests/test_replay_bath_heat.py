import unittest

from benchmarks.replay_bath_balance import balance, case, solve


class Heat(unittest.TestCase):
    def test_signed_contributions(self):
        data = case()
        row = solve(**data)
        report = balance(data, row)
        self.assertLess(abs(report["heat_closure_W"]), 1.e-53)
        self.assertLess(max(map(abs, report["reaction_error_at_applied_h_W"])), 1.e-12)
        self.assertLess(max(map(abs, report["axial_error_at_applied_h_W_m2"])), 1.e-8)
        self.assertLess(report["transverse_peak_W_m2"], 1.e-8)
        # A changed mean at the same heat and coefficient shifts equal
        # amounts between integration and temperature contributions.
        changed = balance(data, dict(row, mean_temperature_K=row["mean_temperature_K"]+.1))
        delta = {k: v-report["heat_contributions_W"][k]
                 for k, v in changed["heat_contributions_W"].items()}
        self.assertAlmostEqual(delta["thermal"], row["h_W_m2K"]*1.e-5)
        self.assertAlmostEqual(delta["integration"], -delta["thermal"])

    def test_reaction_swap(self):
        data = case()
        row = solve(**data)
        sinks = row["result"]["fields"]["sink_W"]
        sinks[0], sinks[2] = sinks[2], sinks[0]
        report = balance(data, row)
        self.assertLess(abs(report["boundary_sum_W"]), 1.e-12)
        self.assertGreater(max(report["reaction_error_at_applied_h_W"]), .03)
