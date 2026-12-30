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

    def test_thickness_feedback(self):
        from benchmarks.bow_thickness import study
        linear, quadratic, quartic = [study(3, q) for q in (1, 2, 4)]
        self.assertLess(quadratic["feedback_rad"][1], linear["feedback_rad"][1])
        self.assertLess(linear["feedback_rad"][1], 0)
        self.assertGreater(quartic["feedback_rad"][1], 0)
        for result in (quadratic, quartic):
            first = result["coupled"]["windows"][0]
            self.assertAlmostEqual(first["integrated_change_rad"], first["mean_change_rad"],
                                   delta=1e-10)
            previous = result["coupled"]["initial_deviation_J"]
            for i, window in enumerate(result["coupled"]["windows"]):
                self.assertLess(window["end_deviation_J"], previous)
                previous = window["end_deviation_J"]
                frozen = result["frozen"]["windows"][i]
                self.assertFalse(any(frozen["end_bubbles_K"]))
                self.assertAlmostEqual(frozen["mean_change_rad"],
                                       linear["frozen"]["windows"][i]["mean_change_rad"], delta=1e-14)

    def test_bubble_conduction(self):
        import json
        from pathlib import Path
        import numpy as np
        from benchmarks.bow_transient import matrices
        case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
        case["degree"] = 3
        C, G = matrices(case, 6)[4:6]
        self.assertGreater(np.linalg.eigvalsh(C)[0], 0)
        # P2-P0 = 6s(s-1) on the physical thickness fraction s.
        self.assertAlmostEqual(C[2, 2], 2.4e6*1e-9*6/5)
        self.assertAlmostEqual(G[2, 2], 150*1e-3*12)
        self.assertFalse(G[:2, 2:].any())
