import unittest
from unittest.mock import patch

from benchmarks.fixture_dynamic_cross import cross


def sample(run, steps, *args, **kwargs):
    grid, p = run["thermal"], run["mechanical"][0]
    if run.get("fail") and steps == 2 and p == 2:
        return dict(unresolved="pressure", failed_step=1, history=[dict(time_s=0.)])
    start = 10*p
    avg = start+steps*p
    return dict(thermal=grid, mechanical=run["mechanical"], steps=steps,
                dynamic_exposure=dict(mean_nrad=avg), mean_nrad=avg+steps,
                history=[dict(tilt_nrad=start), dict(tilt_nrad=start+3*steps*p,
                         dynamic=dict(switched=1, interior_excursions=0, stop_N=3.,
                                      residual_N=1.e-14), reaction_N=4., residual_W=1.e-12)])


class Cross(unittest.TestCase):
    @patch("benchmarks.fixture_dynamic_cross.transient", side_effect=sample)
    @patch("benchmarks.fixture_dynamic_cross.study")
    def test_space_time(self, study, transient):
        study.side_effect = lambda method, a, b, c, d, **kw: dict(thermal=(a, b), mechanical=(c, d))
        result = cross("mechanical_plane")
        self.assertEqual(study.call_count, 2)
        self.assertEqual(transient.call_count, 4)
        changes = result["changes"]
        self.assertEqual(changes["space_at_fine_time"]["mean_nrad"], 12)
        self.assertEqual(changes["space_at_fine_time"]["drift_nrad"], 2)
        self.assertEqual(changes["interaction"]["initial_nrad"], 0)
        self.assertEqual(changes["interaction"]["drift_nrad"], 1)
        self.assertEqual(changes["interaction"]["final_drift_nrad"], 3)
        self.assertEqual(changes["interaction"]["trapezoid_minus_velocity_nrad"], 0)
        self.assertEqual(result["rows"]["both"]["max_stop_difference_N"], 1.)
        study.side_effect = lambda method, a, b, c, d, **kw: dict(thermal=(a,b), mechanical=(c,d),
                                                                  fail=True)
        result = cross("mechanical_plane")
        self.assertNotIn("changes", result)
        self.assertIn("unresolved", result)
        self.assertEqual(result["rows"]["both"]["history"], [dict(time_s=0.)])
        self.assertIn("drift_nrad", result["rows"]["space"])

    def test_arguments(self):
        with self.assertRaises(ValueError):
            cross("unknown")
        with self.assertRaises(ValueError):
            cross("mechanical_layers", counts=(1, 1, 1, 0))
