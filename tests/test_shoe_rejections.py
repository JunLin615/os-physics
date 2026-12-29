import unittest

from benchmarks.shoe_rejections import audit, branches


class RejectAudit(unittest.TestCase):
    def test_balance_from_hot_state(self):
        start = 311.3317882048747
        row, = branches(start, .5)
        temp = row["temperature_K"]
        self.assertAlmostEqual(temp, 317.59681213)
        delta_force = row["compression_N"]-521.4413815779208
        self.assertAlmostEqual(2*(temp-start)+row["heat_J"],
                               .4e-6*(start+temp)/2*delta_force)

    def test_rejected_prefix(self):
        r = audit()
        run = r["run"]
        self.assertEqual(run["accepted"], [1,2,4,5])
        self.assertAlmostEqual(r["selected_heat_J"], 0.)
        first = run["attempts"][0]
        self.assertEqual(first["reason"], "spread")
        self.assertEqual(run["attempts"][3]["start_K"], 300.)
        cold, middle, hot = first["roots"]
        self.assertFalse(middle["nearest_for_trials"])
        self.assertEqual(hot["nearest_for_trials"], [0])
        self.assertAlmostEqual(cold["paths"][0]["final_change_K"], 0.)
        self.assertAlmostEqual(hot["paths"][0]["total_change_J"], -36.43918839)
        self.assertAlmostEqual(middle["paths"][0]["final_change_K"], 17.52396779)

    def test_unselected_continuations(self):
        r = audit(spread_K=30., spread_N=1500.)
        a, b = r["run"]["attempts"]
        self.assertEqual(len(a["roots"][0]["paths"]), 3)
        self.assertAlmostEqual(a["roots"][2]["paths"][0]["final_change_K"], 0.)
        self.assertAlmostEqual(b["prefix_heat_J"], -22.5998217)
        self.assertAlmostEqual(b["trials"][1]["difference_J"], 0.)

    def test_no_totals_on_failure(self):
        r = audit(iterations=2)
        self.assertNotIn("final_K", r)
        last = r["run"]["attempts"][-1]
        self.assertEqual(last["reason"], "unresolved_start")
        self.assertNotIn("paths", last["roots"][0])
