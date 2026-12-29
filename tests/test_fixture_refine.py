import unittest
from unittest.mock import patch

from benchmarks.fixture_gradient import brick
from benchmarks.fixture_patch import summarize
from benchmarks.fixture_refine import study


class FixtureRefine(unittest.TestCase):
    def test_detached_from_compressed_seed(self):
        # A 1 um gap stays open. Series resistances give 1-D heat flow.
        expected = .020*.008*(300.1-299.02)/(.004/100+1/2500)
        for method, seed in ((brick, dict(start_nm=-1001.)),
                             (summarize, dict(initial_Pa=1000.))):
            result = method(gap_nm=1000., bath_K=299.02,
                            modulus_slope_per_K=-.002, **seed)
            self.assertEqual(result["compression_N"], 0.)
            self.assertAlmostEqual(result["total_W"], expected, places=9)

    def test_mixed_effects_and_missing_corner(self):
        def synthetic(plane, layers, curve_order, start_nm, **kwargs):
            self.assertEqual(start_nm, -18.21)
            if plane == layers == 2 and curve_order == 12:
                raise ArithmeticError("failed cut")
            return dict(tilt_rad=1e-9*plane*layers*curve_order)

        with patch("benchmarks.fixture_refine.brick", side_effect=synthetic):
            group = next(study(starts_Pa=(1000.,)))
        self.assertEqual(group["rows"][-1]["unresolved"], "failed cut")
        self.assertIsNone(group["effects_nrad"]["pzc"])
        self.assertAlmostEqual(group["effects_nrad"]["pc"], 6.)
        self.assertAlmostEqual(group["effects_nrad"]["pz"], 6.)

    def test_invalid_starts(self):
        with self.assertRaises(ValueError):
            next(study(starts_Pa=(-1.,)))
        with self.assertRaises(ValueError):
            summarize(False, initial_Pa=0.)
