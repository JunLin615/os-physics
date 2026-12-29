import unittest
from unittest.mock import patch

from benchmarks.fixture_envelope import corners
from benchmarks.fixture_patch import case


class FixtureEnvelope(unittest.TestCase):
    def test_joint_corners_and_mesh_interaction(self):
        def response(local, gap_nm, bath_K, plane, layers, depth):
            self.assertFalse(local)
            self.assertEqual(plane*2**depth, 4)
            return dict(tilt_rad=(bath_K-299.)*1e-5 + gap_nm*1e-9 + plane*layers*1e-9,
                        compression_N=1/gap_nm + plane*.001 - layers*.002)
        with patch("benchmarks.fixture_envelope.summarize", side_effect=response) as run:
            data = corners(local=False, layers=[2, 4])
        self.assertEqual(run.call_count, 16)
        self.assertEqual(data["law"], "uniform")
        self.assertEqual(data["refined"]["sign"], "unresolved")
        self.assertEqual(data["refined"]["peak_absolute_tilt_index"], 3)
        self.assertEqual(data["refined"]["peak_compression_index"], 0)
        for row in data["corners"]:
            for key, expect in dict(plane=4e-9, thickness=4e-9, mixed=2e-9).items():
                self.assertAlmostEqual(row["delta_rad"][key], expect, places=19)
            self.assertAlmostEqual(row["delta_N"]["mixed"], 0.)
            self.assertAlmostEqual(row["delta_N"]["thickness"], -.004)

    def test_registered_windows_and_gap(self):
        def anchors(p, n):
            model = case(plane=p, layers=n, gap_nm=17.21, depth=3-p)["model"]
            a = model["anchors"]
            self.assertEqual(a["shoe"]["stop"].pop("subdivisions"), 3-p)
            self.assertAlmostEqual(a["shoe"]["stop"]["gap_m"], 17.21e-9, places=18)
            return a
        self.assertEqual(anchors(1, 1), anchors(2, 4))

    def test_unresolved(self):
        for bad in (dict(gap_error_nm=18.), dict(bath_error_K=1e-22), dict(depth=5),
                    dict(layers=(2, 2)), dict(gap_nm=float("nan"))):
            with self.assertRaises(ValueError):
                corners(**bad)
        with patch("benchmarks.fixture_envelope.summarize",
                   return_value=dict(tilt_rad=float("inf"), compression_N=.02)):
            with self.assertRaises(ArithmeticError):
                corners()
