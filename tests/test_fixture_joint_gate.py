import unittest
from unittest.mock import patch

from benchmarks.fixture_joint_gate import compare
from benchmarks.fixture_patch_pulse import cross
from test_fixture_pulse_exposure import trace


class JointGate(unittest.TestCase):
    @patch("benchmarks.fixture_patch_pulse.study", return_value={})
    @patch("benchmarks.fixture_patch_pulse.compare", return_value=dict(unresolved="no solve"))
    def test_mesh_and_front(self, solve, study):
        for axis, shape in (("coupled_layers", (1, 2, 1, 2)), ("coupled_plane", (2, 1, 2, 1)),
                            ("coupled_all", (2, 2, 2, 2))):
            r = cross(axis, depth=3, alpha_per_s=1, beta_s=.01)
            self.assertIn("unresolved", r)
            self.assertEqual(study.call_args.args[1:], shape)
            self.assertEqual(solve.call_args.kwargs["front_depth"], 4)
            self.assertEqual(solve.call_args.kwargs["beta_s"], .01)

    def test_common_exposure(self):
        def run(axis, change):
            def line(v):
                return trace([0, 4], 5+v, v, 0)
            return dict(axis=axis, counts=[1]*4, mass="consistent", depth=2,
                        transfer_J=1.e-7, substeps=1, stations_m=[], rows=dict(base={}, time={}),
                        angle_traces=dict(base=line(0), time=line(0),
                                          space=line(change), both=line(-change)))
        joint = run("coupled_layers", 8)
        singles = [run(k, v) for k, v in zip(("front_depth", "thermal_layers", "mechanical_layers"),
                                             (1, 2, 4))]
        r = compare(joint, singles, 0, 1, 1, 2)
        self.assertEqual(r["base"]["minimum_nrad"], [1.5]*2)
        self.assertEqual(r["time"]["minimum_nrad"], [-3.]*2)
        singles[0]["beta_s"] = .1
        with self.assertRaises(ValueError):
            compare(joint, singles, 0, 1, 1, 2)
        joint["unresolved"] = "failed"
        self.assertIn("unresolved", compare(joint, singles, 0, 1, 1, 2))
