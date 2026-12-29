import json
from pathlib import Path
import unittest

import numpy as np
from os_physics import solve


class Sampling(unittest.TestCase):
    def setUp(self):
        self.case = json.loads(Path("examples/shutter_random.json").read_text())
        self.spec = self.case["cross_spectrum"]
        self.spec["sampling"] = dict(sample_rate_Hz=200., lag_samples=[-1, 0, 1])

    def test_nyquist_and_covariance(self):
        out = solve(self.case)
        s = out["sampling"]
        np.testing.assert_allclose(s["signed_folded_Hz"], [80., 100., -75.])
        cov = np.asarray(s["lag_covariance_rad2"])
        np.testing.assert_allclose(cov[0].T, cov[2])
        np.testing.assert_allclose(cov[1], out["linear_covariance_rad2"])
        np.testing.assert_allclose(np.square(s["in_band_rms_rad"])+np.square(s["above_nyquist_rms_rad"]),
                                   np.diag(cov[1]))
        psd = np.array([row["linear_psd_rad2_Hz"][-1] for row in out["exposures"]])
        np.testing.assert_allclose(np.square(s["above_nyquist_rms_rad"]), 12.5*psd)

    def test_phase_and_filter_by_primitive(self):
        self.spec["sampling"]["lowpass_Hz"] = [50., 90.]
        result = solve(self.case)["sampling"]
        # Only far is shifted by 2.5 ms. Apply time shift on row i, not column j.
        cov = np.zeros((2, 2))
        for f, df in zip((80, 100, 125), (10, 22.5, 12.5)):
            w = 2j*np.pi*f
            avg = np.expm1(.002*w)/(.002*w)
            a = np.ones(2)/(1+1j*f/50.)
            b = np.exp(w*np.array([0., .0025]))/(1+1j*f/90.)
            for source in (a+.8j*b, -.6*b):
                z = avg*source*1e-7
                cov += df*np.outer(z*np.exp(w/200), z.conj()).real
        np.testing.assert_allclose(result["lag_covariance_rad2"][2], cov)
        self.assertGreater(abs(cov[0, 1]-cov[1, 0]), 1.e-16)

    def test_validation(self):
        for key, value in (("sample_rate_Hz", 0.), ("lag_samples", [True]), ("lowpass_Hz", [2., -3.])):
            bad = dict(self.spec["sampling"], **{key: value})
            with self.assertRaises(ValueError):
                solve(dict(self.case, cross_spectrum=dict(self.spec, sampling=bad)))

    def test_averages_from_pairwise_covariance(self):
        self.spec["sampling"].update(lag_samples=list(range(10)), average_counts=[1, 3, 5],
                                     lowpass_Hz=[50., 90.])
        data = solve(self.case)["sampling"]
        diag = np.diagonal(data["lag_covariance_rad2"], axis1=1, axis2=2)
        for row in data["averages"]:
            n = row["samples"]
            lag = np.subtract.outer(np.arange(n), np.arange(n))
            var = diag[abs(lag)].mean(axis=(0, 1))
            cross = diag[n+lag].mean(axis=(0, 1))
            np.testing.assert_allclose(np.square(row["mean_rms_rad"]), var)
            np.testing.assert_allclose(np.square(row["allan_deviation_rad"]), var-cross)

    def test_synchronous_alias(self):
        from benchmarks.angle_stability import setup
        row = solve(setup(512.))["sampling"]["averages"][-1]
        expected = 1.e-6*np.sinc(.00025*512)/np.sqrt(2)
        np.testing.assert_allclose(row["mean_rms_rad"], expected)
        np.testing.assert_allclose(row["above_nyquist_mean_rms_rad"], expected)
        self.assertLess(row["allan_deviation_rad"][0], 1.e-19)
        for counts in ([], [0], [-1], [True], [2.5], 1):
            self.spec["sampling"]["average_counts"] = counts
            with self.assertRaises(ValueError):
                solve(self.case)
