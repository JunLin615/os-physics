import unittest
from unittest.mock import patch

from benchmarks.fixture_choice import screen


class FixtureChoice(unittest.TestCase):
    def test_distinct_governing_samples_and_inclusive_limits(self):
        def study(error_K, gap_nm, plane, layers, depth):
            self.assertEqual((error_K,plane,depth), (.01,2,1))
            return dict(samples=[
                dict(bath_K=k,
                     uniform=dict(tilt_rad=1e-9, compression_N=.01*layers),
                     local=dict(tilt_rad=-gap_nm*1e-9/layers, compression_N=.001))
                for k in (298.99,299.,299.01)])
        with patch("benchmarks.fixture_choice.scan", side_effect=study):
            a,b = screen([1.,2.], 1.5e-9, .02, error_K=.01, plane=2)["candidates"]
            self.assertTrue(a["meets_samples"])
            self.assertFalse(b["meets_samples"])
            worst = b["samples"][b["worst_tilt_index"]]
            self.assertEqual((worst["layers"], worst["law"]), (1,"local"))
            self.assertLess(worst["tilt_margin_rad"], 0.)
            pressure = b["samples"][b["worst_force_index"]]
            self.assertEqual((pressure["layers"], pressure["law"]), (2,"uniform"))
            self.assertEqual(pressure["force_margin_N"], 0.)
            self.assertEqual(len(b["samples"]), 12)
            self.assertFalse(screen([1.], 2e-9, .019, error_K=.01, plane=2)["candidates"][0]["meets_samples"])

    def test_no_silent_acceptance(self):
        for overrides in (dict(layers=[]), dict(plane=0), dict(depth=-1),
                          dict(tilt_limit_rad=float("nan")), dict(gaps_nm=[]),
                          dict(gaps_nm=[-1.]), dict(force_limit_N=0)):
            settings = dict(gaps_nm=[0.], tilt_limit_rad=1e-8, force_limit_N=.1)
            with self.assertRaises(ValueError):
                screen(**{**settings, **overrides})
        with patch("benchmarks.fixture_choice.scan", side_effect=RuntimeError("unresolved")):
            with self.assertRaisesRegex(RuntimeError, "unresolved"):
                screen([0.], 1e-8, .1)
