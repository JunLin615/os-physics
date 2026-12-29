import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.fixture_paired import contrasts, study


def run(x):
    samples = [dict(delta_K=y, stress_Pa=np.eye(3)*y,
                    displacement_m=[3*y, 0, -4*y]) for y in (x, -x)]
    return dict(history=[dict(tilt_nrad=x)], source_delta_K=[x, 0],
                path=dict(samples=samples, mean_normal_Pa=2*x))


class PairedRefinement(unittest.TestCase):
    def test_signed_interaction(self):
        out = contrasts([run(x) for x in (1, 3, 4, 2)], np.array([.25, .75]))
        interaction = out["interaction"]
        self.assertEqual(interaction["mean_normal_Pa"], -8)
        self.assertEqual(interaction["rms_displacement_m"], 20)
        self.assertAlmostEqual(interaction["rms_stress_Pa"], 4*np.sqrt(3))
        self.assertEqual(interaction["rms_source_delta_K"], 2)
        for key, other in (("thermal", "mechanical"), ("mechanical", "thermal")):
            self.assertEqual(interaction["tilt_nrad"],
                             out[key+"_at_fine_"+other]["tilt_nrad"]-out[key]["tilt_nrad"])

    def test_partial_evidence(self):
        rows = [run(x) for x in range(4)]
        rows[1]["path"]["samples"][0] = dict(unresolved="interface")
        rows[2]["path"]["unresolved"] = "incomplete"
        rows[3] = dict(unresolved="exhausted")
        out = contrasts(rows, np.array([.25, .75]))
        self.assertEqual(out["thermal"]["tilt_nrad"], 1)
        self.assertIn("unresolved", out["thermal"])
        self.assertNotIn("rms_stress_Pa", out["thermal"])
        self.assertEqual(out["mechanical"]["rms_displacement_m"], 10)
        self.assertNotIn("mean_normal_Pa", out["mechanical"])
        self.assertIn("unresolved", out["interaction"])
        self.assertNotIn("tilt_nrad", out["interaction"])
        with self.assertRaises(ValueError):
            contrasts(rows[:-1], np.array([.25, .75]))

    def test_matching_probes(self):
        failed = dict(unresolved="exhausted")
        for refine, fine in ((False, (1, 4)), (True, (2, 2))):
            with patch("benchmarks.fixture_paired.pair",
                       return_value=dict(uniform=failed, gradient=failed)) as solve:
                result = study(True, refine_plane=refine)
                for call, shape, thermal in zip(solve.call_args_list,
                                                [(1, 2), (1, 2), fine, fine], [2, 4, 2, 4]):
                    self.assertEqual(call.args, (*shape, True))
                    self.assertEqual(call.kwargs["thermal_plane"], thermal)
                    self.assertEqual(call.kwargs["thermal_layers"], 2*thermal)
                    np.testing.assert_array_equal(call.kwargs["probes"], result["points_m"])
                self.assertIn("unresolved", result["gradient"]["thermal"])
