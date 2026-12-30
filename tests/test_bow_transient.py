import unittest

from benchmarks.bow_transient import compare


class SwitchedBow(unittest.TestCase):
    def test_transient(self):
        for degree in (3, 4):
            result = compare(degree)
            for row in result["unchanged"]["windows"]:
                self.assertEqual(row["mean_change_rad"], 0.)
                self.assertEqual(row["end_deviation_J"], 0.)
            for name in ("frozen", "coupled"):
                run = result[name]
                self.assertAlmostEqual(run["initial_rad"], result["before_trial_rad"], delta=1e-14)
                self.assertAlmostEqual(run["final_static_rad"], result["after_trial_rad"], delta=1e-14)
                self.assertGreater(run["switch_work_J"], 0.)
                energy = run["initial_deviation_J"]
                for row in run["windows"]:
                    self.assertGreater(row["end_deviation_J"], 0.)
                    self.assertLess(row["end_deviation_J"], energy)
                    energy = row["end_deviation_J"]
                    if name == "frozen":
                        self.assertEqual(row["end_delta_K"], [0., 0.])
                    else:
                        low, high = row["end_delta_K"]
                        self.assertLess(low, 0.)
                        self.assertGreater(high, 0.)
                if degree == 3:
                    first = run["windows"][0]
                    self.assertLess(abs(first["integrated_change_rad"]-first["mean_change_rad"]), 1e-10)
            # The second exposure's feedback contrast reverses with degree.
            contrast = (result["coupled"]["windows"][1]["mean_change_rad"]
                        - result["frozen"]["windows"][1]["mean_change_rad"])
            self.assertGreater(contrast*(degree-3.5), 0.)
