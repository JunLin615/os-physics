import unittest

import numpy as np
from scipy.signal import csd

from os_physics import solve
from os_physics.sensor_spectrum import estimate, expand


class RecordSpectrum(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(7)
        self.left = rng.normal(size=47)
        self.right = np.roll(self.left, 2)
        self.data = dict(source="synthetic", dt_s=.125, segment_samples=16, overlap_samples=8,
                         window="hann", remove_mean=True,
                         displacement_m=dict(x=self.left.tolist(), y=self.right.tolist()))

    def test_welch(self):
        out = estimate(**self.data)
        # SciPy conjugates the first input, so reverse the order.
        hz, density = csd(self.right, self.left, fs=8., window="hann", nperseg=16, noverlap=8)
        np.testing.assert_allclose(out["frequencies_Hz"], hz)
        self.assertEqual(out["unused_tail_samples"], 7)
        s = np.array(out["real_m2_Hz"])+1j*np.array(out["imag_m2_Hz"])
        np.testing.assert_allclose(s[:, 0, 1], density, atol=1e-15)
        np.testing.assert_allclose(out["spectral_mean_square_m2"], out["windowed_mean_square_m2"])

    def test_dc_and_nyquist(self):
        self.data.update(displacement_m={"x": [1., 3.]*8}, window="boxcar", remove_mean=False)
        channel = dict(name="x", transfer=[[0, 1, 0, 0, 0], [4, 1, 0, 0, 0]])
        study = dict(kind="shutter", frame="bench", source="test", baseline_m=1.,
                     windows_s=[[0., .125]*2], cross_spectrum=dict(inputs=[channel], record=self.data))
        result = solve(study)
        np.testing.assert_allclose(result["record_spectrum"]["spectral_mean_square_m2"], [5.])
        self.assertAlmostEqual(result["linear_covariance_rad2"][0][0], 4.+(2/np.pi)**2)

    def test_harmonic_equivalence(self):
        from benchmarks.support_record import case
        model = case()
        result = solve(model)
        spec = model.pop("cross_spectrum")
        a, b = [np.array(row["pattern"]) for row in spec["inputs"]]
        motion = 1.e-7*(a-1j*b)
        model.pop("exposure")
        direct = solve(dict(model, drive_Hz=[8.], prescribed_real_m=[motion.real.tolist()],
                            prescribed_imag_m=[motion.imag.tolist()]))["samples"][0]
        np.testing.assert_allclose(result["input_W"], direct["input_W"])
        z = np.array(direct["displacement_real_m"])+1j*np.array(direct["displacement_imag_m"])
        rms = abs(z[0, 2]-z[1, 2])*np.sinc(8*.005)/np.sqrt(2)
        np.testing.assert_allclose(result["exposures"][0]["linear_rms_rad"], rms)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            estimate(**dict(self.data, segment_samples=15))
        for extra in (dict(subdivisions=2), dict(inputs=[dict(name="x")]), dict(real_m2_Hz=[])):
            with self.assertRaises(ValueError):
                expand(dict(record=self.data, **extra))

    def test_influence_against_reanalysis(self):
        from benchmarks.record_influence import burst
        data = burst(0)
        result = solve(data)
        rows = result["segment_influence"]
        np.testing.assert_allclose(rows["pooled_rms_rad"], [x["linear_rms_rad"] for x in result["exposures"]])
        for trace in data["cross_spectrum"]["record"]["displacement_m"].values():
            del trace[64:128]
        ref = solve(data)
        np.testing.assert_allclose(rows["leave_one_out_rms_rad"][1],
                                   [x["linear_rms_rad"] for x in ref["exposures"]])

    def test_overlap_and_single_record(self):
        inputs = [dict(name=k, transfer=[[f, 1, 0, 0, 1] for f in (0, 4)]) for k in ("y", "x")]
        model = dict(kind="shutter", frame="bench", source="synthetic", baseline_m=.1,
                     windows_s=[[0, .005, .001, .006]],
                     cross_spectrum=dict(inputs=inputs, record=self.data))
        self.data["segment_influence"] = True
        for n in (16, 40):
            self.data.update(segment_samples=n)
            out = solve(model)
            diag = out["segment_influence"]
            np.testing.assert_allclose(diag["pooled_rms_rad"], [out["exposures"][0]["linear_rms_rad"]])
            self.assertEqual(diag["leave_one_out_rms_rad"] is None, n == 40)

    def test_accelerometer_drive(self):
        from benchmarks.base_acceleration import case
        from benchmarks.support_record import case as displacement
        actual = solve(case())
        expected = solve(displacement())
        np.testing.assert_allclose(actual["input_W"], expected["input_W"])
        np.testing.assert_allclose(actual["segment_influence"]["pooled_rms_rad"],
                                   [row["linear_rms_rad"] for row in expected["exposures"]])
        record = actual["record_spectrum"]
        np.testing.assert_allclose(record["spectral_mean_square_m2"], [5e-15]*2)
        np.testing.assert_allclose(record["excluded_mean_square_m2_s4"], [2e-10]*2)
        np.testing.assert_allclose(record["windowed_mean_square_m2_s4"],
                                   np.add(record["retained_mean_square_m2_s4"],
                                          record["excluded_mean_square_m2_s4"]))

    def test_accelerometer_nyquist_and_cutoff(self):
        del self.data["displacement_m"]
        self.data.update(acceleration_m_s2=dict(x=[1., 3.]*8), remove_mean=False, window="boxcar",
                         integration_band_Hz=[4., 4.])
        out = estimate(**self.data)
        np.testing.assert_allclose(out["spectral_mean_square_m2"], [(2*np.pi*4)**-4])
        np.testing.assert_allclose(out["excluded_mean_square_m2_s4"], [4.])
        for band in (None, [0., 4.], [2., 5.], [2., 1.], [.1, .3]):
            with self.assertRaises(ValueError):
                estimate(**dict(self.data, integration_band_Hz=band))
        with self.assertRaises(ValueError):
            estimate(**dict(self.data, displacement_m=dict(x=self.left.tolist())))
