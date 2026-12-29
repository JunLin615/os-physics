import json
from pathlib import Path
import unittest

import numpy as np
from os_physics.project import run


class ModalDesign(unittest.TestCase):
    def setUp(self):
        case = json.loads(Path("studies/shear.json").read_text())
        channels = case["channels"]
        channels["xz"] = dict(channels["x"], direction=(np.array([1., 0, 1])/np.sqrt(2)).tolist())
        self.data = dict(model=case["model"], channels=channels, frame="bench", source="unit noise",
                         layouts=dict(one=["x"], axes=["x", "y"], tilted=["xz", "y"]),
                         target=[0, 1], tolerance_m=1.e-10, cluster_Hz=.1, rank_rtol=1.e-8,
                         noise_m2=dict(channels=list(channels), covariance=np.eye(4).tolist()))

    def test_shear_and_axial_leakage(self):
        layouts = run(self.data, "modal_design")["layouts"]
        self.assertEqual(layouts["one"]["nullity"], 1)
        self.assertIsNone(layouts["one"]["noise_rms_m_sqrt_kg"])
        # Each free translation has 20 kg generalized mass per unit tip amplitude.
        self.assertAlmostEqual(layouts["axes"]["noise_rms_m_sqrt_kg"], np.sqrt(40))
        self.assertAlmostEqual(layouts["axes"]["leakage_gain"], 0.)
        self.assertAlmostEqual(layouts["tilted"]["noise_rms_m_sqrt_kg"], np.sqrt(60))
        self.assertAlmostEqual(layouts["tilted"]["leakage_gain"], 1.)

    def test_units_and_order(self):
        baseline = run(self.data, "modal_design")["layouts"]["tilted"]
        self.data["noise_m2"]["covariance"] = (np.eye(4)*1.e-18).tolist()
        self.data["layouts"]["tilted"].reverse()
        trial = run(self.data, "modal_design")["layouts"]["tilted"]
        np.testing.assert_allclose(trial["worst_noise_std_m_sqrt_kg"],
                                   1.e-9*baseline["worst_noise_std_m_sqrt_kg"])
        self.assertAlmostEqual(trial["leakage_gain"], baseline["leakage_gain"])

    def test_bad_design(self):
        for change in (dict(layouts={"a": ["y", "y"]}), dict(target=[1]),
                       dict(target=[0, 0]), dict(frame="lab"), dict(rank_rtol=0)):
            with self.assertRaises(ValueError):
                run(dict(self.data, **change), "modal_design")

    def test_independent_decay_primitive(self):
        from scipy.linalg import expm
        from os_physics.modal_design import _history
        windows = [[0., .01], [.015, .031]]
        hz = np.array([4., 5., 12.])
        zeta = .12
        values = _history(hz, windows, zeta)
        for i, (a, b) in enumerate(windows):
            for j, f in enumerate(hz):
                A = 2*np.pi*f*np.array([[0., 1.], [-1., -2*zeta]])
                average = np.linalg.solve(A, expm(A*b)-expm(A*a))/(b-a)
                np.testing.assert_allclose(values[i, j], average[0], atol=1.e-14)

    def test_phase_alias(self):
        period = 2*np.pi/np.sqrt(4000)
        self.data["ringdown"] = dict(windows_s=[[0, .001], [period, period+.001]], damping_ratio=0)
        self.assertEqual(run(self.data, "modal_design")["layouts"]["axes"]["rank"], 2)
        self.data["ringdown"]["windows_s"][1] = [period/4, period/4+.001]
        self.assertEqual(run(self.data, "modal_design")["layouts"]["axes"]["rank"], 4)

    def test_bad_time(self):
        for windows in ([], [[0, 0]], [[0, .01], [.009, .02]]):
            study = dict(self.data, ringdown=dict(windows_s=windows, damping_ratio=.01))
            with self.assertRaisesRegex(ValueError, "windows_s"):
                run(study, "modal_design")

    def test_holdout_and_unknown(self):
        # z is unmeasured. xz has noise correlated with training x.
        self.data["readings_m"] = {"x": [2.], "y": [3.], "xz": [1.]}
        cov = np.eye(4)
        cov[0, 3] = cov[3, 0] = .5
        self.data["noise_m2"]["covariance"] = cov.tolist()
        result = run(self.data, "modal_design")["layouts"]
        self.assertIsNone(result["one"]["fit"])
        fit = result["axes"]["fit"]
        channels = fit["channels"]
        self.assertNotIn("error_m", channels["z"])
        self.assertAlmostEqual(channels["xz"]["predicted_m"][0], np.sqrt(2))
        self.assertAlmostEqual(channels["xz"]["error_std_m"][0]**2, 1.5-1/np.sqrt(2))
        self.assertEqual(fit["degrees_of_freedom"], 0)
        self.assertAlmostEqual(np.trace(fit["covariance_m2_kg"]), 40.)

    def test_reconstruction_independent_primitive(self):
        from benchmarks.sensor_reconstruction import study
        data = study()
        y = data["readings_m"]
        y["x"] = (np.asarray(y["x"])-1.e-9).tolist()
        y["y"] = (np.asarray(y["y"])+2.e-9).tolist()
        row = run(data, "modal_design")["layouts"]["pair"]["fit"]
        self.assertLess(row["whitened_residual_squared"], 1.e-16)
        self.assertEqual(row["degrees_of_freedom"], 12)
        np.testing.assert_allclose(row["channels"]["sum"]["error_m"], 0., atol=1.e-18)
        np.testing.assert_allclose(row["channels"]["difference"]["predicted_m"],
                                   (np.asarray(y["x"])-y["y"])/np.sqrt(2), atol=1.e-18)
        y.pop("x")
        with self.assertRaisesRegex(ValueError, "every sensor"):
            run(data, "modal_design")

    def test_correlated_windows_by_full_gls(self):
        from benchmarks.window_noise import case
        from scipy.linalg import expm
        data = case(.8)
        fit = run(data, "modal_design")["layouts"]["pair"]["fit"]
        matrix = np.array([[0, 1], [-4000, -.04*np.sqrt(4000)]])
        windows = data["ringdown"]["windows_s"]
        response = [np.linalg.solve(matrix, expm(matrix*b)-expm(matrix*a))[0]/(b-a)
                    for a, b in windows]
        design = np.kron(response, np.eye(2))
        cov = np.kron(data["window_correlation"], data["noise_m2"]["covariance"])
        obs = np.arange(len(cov)).reshape(-1, 4)
        train = obs[:, :2].ravel()
        weight = np.linalg.inv(cov[np.ix_(train, train)])
        estimator = np.linalg.solve(design.T @ weight @ design, design.T @ weight)
        y = np.array([data["readings_m"][k] for k in ("x", "y")]).T.ravel()
        residual = design @ estimator @ y - y
        self.assertAlmostEqual(fit["whitened_residual_squared"], residual @ weight @ residual)
        for name, idx, direction in (("x", 0, [1, 0]), ("sum", 2, np.ones(2)/np.sqrt(2))):
            transform = np.zeros((len(windows), len(cov)))
            transform[:, train] = np.kron(response, direction) @ estimator
            transform[np.arange(len(windows)), obs[:, idx]] -= 1
            ref = np.diag(transform @ cov @ transform.T)
            np.testing.assert_allclose(np.square(fit["channels"][name]["error_std_m"]), ref)

    def test_invalid_window_correlation(self):
        from benchmarks.window_noise import case
        for corr in (np.eye(7), np.eye(8)*2, np.ones((8, 8)), np.triu(np.ones((8, 8)))):
            with self.assertRaisesRegex(ValueError, "window_correlation"):
                run(dict(case(.5), window_correlation=corr.tolist()), "modal_design")

    def test_unknown_baseline(self):
        from benchmarks.sensor_baseline import drift
        data = drift()
        fit = run(data, "modal_design")["layouts"]["pair"]["fit"]
        self.assertEqual(fit["degrees_of_freedom"], 8)
        for name, offset, slope in (("x", 1.e-9, 4.e-7), ("y", -2.e-9, -2.e-7)):
            row = fit["channels"][name]
            np.testing.assert_allclose(row["zero_at_release_m"], offset)
            np.testing.assert_allclose(row["drift_m_s"], slope)
            mid = np.mean(data["ringdown"]["windows_s"], axis=1)
            np.testing.assert_allclose(row["error_m"], -(offset+slope*mid))
        self.assertNotIn("drift_m_s", fit["channels"]["sum"])
        np.testing.assert_allclose(fit["channels"]["sum"]["error_m"], 0., atol=1.e-18)
        with self.assertRaisesRegex(ValueError, "fit_baseline"):
            run(dict(data, fit_baseline="quadratic"), "modal_design")

    def test_baseline_consumes_observations(self):
        self.data["ringdown"] = dict(windows_s=[[0, .001], [.02, .021]], damping_ratio=.01)
        for trend, rank in ((None, 4), ("constant", 2), ("linear", 0)):
            out = run(dict(self.data, fit_baseline=trend), "modal_design")
            self.assertEqual(out["layouts"]["axes"]["rank"], rank)

    def test_parameter_bias_by_state_space(self):
        from benchmarks.window_noise import case
        from scipy.linalg import expm
        data = case(.6)
        data["fit_baseline"] = "linear"
        data["parameter_cases"] = dict(nominal=dict(frequency_scale=1., damping_ratio=.02),
                                       trial=dict(frequency_scale=1.03, damping_ratio=.07))
        result = run(data, "modal_design")["layouts"]["pair"]["parameter_bias"]
        self.assertEqual(result["nominal"]["initial_bias_gain"], 0.)
        windows = data["ringdown"]["windows_s"]

        def response(scale, zeta):
            w = np.sqrt(4000)*scale
            matrix = np.array([[0, 1], [-w*w, -2*zeta*w]])
            return np.array([np.linalg.solve(matrix, expm(matrix*b)-expm(matrix*a))[0]/(b-a)
                             for a, b in windows])*[1., np.sqrt(4000)]

        nominal = response(1., .02)
        trial = response(1.03, .07)
        train = np.column_stack((nominal, np.ones(len(windows)), np.mean(windows, axis=1)))
        weight = np.linalg.inv(data["window_correlation"])
        fitted = np.linalg.solve(train.T @ weight @ train, train.T @ weight @ trial)[:2]
        expected = np.linalg.norm(fitted-np.eye(2), ord=2)
        peak = np.linalg.norm(nominal @ fitted-trial, axis=1).max()/np.sqrt(20)
        self.assertAlmostEqual(result["trial"]["initial_bias_gain"], expected)
        self.assertAlmostEqual(result["trial"]["peak_error_per_sqrt_kg"]["sum"], peak)
        data["parameter_cases"]["trial"]["frequency_scale"] = 0
        with self.assertRaisesRegex(ValueError, "frequency_scale"):
            run(data, "modal_design")

    def test_redundant_array_by_geometry(self):
        # Three planar directions plus an axial sensor. Every retained pair
        # must span the shear plane. The weakest pair subtends 45 degrees.
        channels = self.data["channels"]
        channels["sum"] = channels.pop("xz")
        channels["sum"]["direction"] = (np.array([1., 1., 0.])/np.sqrt(2)).tolist()
        self.data["noise_m2"]["channels"] = list(channels)
        self.data["layouts"] = dict(pair=["x", "y"])
        search = dict(candidates=list(channels), count=3, max_layouts=4)
        result = run(dict(self.data, redundancy=search), "modal_design")["redundancy"]
        self.assertEqual(result["layouts"], 4)
        self.assertEqual(result["distinct_evaluations"], 10)
        self.assertEqual(result["full_rank_after_any_loss"], 1)
        best = result["best"]
        self.assertEqual(best["channels"], ["x", "y", "sum"])
        self.assertAlmostEqual(best["worst_noise_std_m_sqrt_kg"], np.sqrt(20/(1-1/np.sqrt(2))))
        self.assertAlmostEqual(best["lost"]["sum"]["worst_noise_std_m_sqrt_kg"], np.sqrt(20))
        search.update(count=2, max_layouts=6)
        self.assertIsNone(run(dict(self.data, redundancy=search), "modal_design")["redundancy"]["best"])
        for change in (dict(max_layouts=5), dict(count=1), dict(candidates=["x", "x"])):
            with self.assertRaises(ValueError):
                run(dict(self.data, redundancy=dict(search, **change)), "modal_design")

    def test_joint_gain_independent_axial_perturbation(self):
        from scipy.linalg import expm
        windows = [[i*.011, i*.011+.002] for i in range(10)]
        data = dict(self.data, ringdown=dict(windows_s=windows, damping_ratio=.01),
                    parameter_cases=dict(trial=dict(frequency_scale=1.05, damping_ratio=.04)),
                    omitted_ratio=.4, fit_baseline="constant")
        rows = run(data, "modal_design")["layouts"]
        self.assertIsNone(rows["one"]["joint_gain"])

        def average(w, scale, damping):
            a = w*np.array([[0., 1.], [-scale**2, -2*scale*damping]])
            return np.array([np.linalg.solve(a, expm(a*t)-expm(a*s))[0]/(t-s)
                             for s, t in windows])

        shear = np.sqrt(4000)
        nominal = average(shear, 1., .01)
        # xz senses the sum of independent shear and axial tip motions
        # with the same projection factor. Append one unknown intercept.
        trial = np.column_stack((average(shear, 1.05, .04),
                                 .4*average(np.sqrt(12000), 1.05, .04)))
        train = np.column_stack((nominal, np.ones(len(windows))))
        bias = np.linalg.lstsq(train, trial, rcond=None)[0][:2] - np.eye(2, 4)
        expected = np.linalg.norm(bias, ord=2)
        self.assertAlmostEqual(rows["tilted"]["parameter_bias"]["trial"]["joint_gain"], expected)
        self.assertGreater(expected, rows["axes"]["joint_gain"])

    def test_joint_filter_on_known_loss(self):
        search = dict(candidates=["x", "xz", "y"], count=3, max_layouts=1, max_joint_gain=.1)
        # x and xz do not independently span shear. Add a y component to xz.
        self.data["channels"]["xz"]["direction"] = (np.ones(3)/np.sqrt(3)).tolist()
        data = dict(self.data, redundancy=search)
        with self.assertRaisesRegex(ValueError, "omitted_ratio"):
            run(data, "modal_design")
        data["omitted_ratio"] = .2
        result = run(data, "modal_design")["redundancy"]
        self.assertEqual(result["full_rank_after_any_loss"], 1)
        self.assertEqual(result["within_joint_limit"], 0)
        self.assertIsNone(result["best"])
        search["max_joint_gain"] = .21
        result = run(data, "modal_design")["redundancy"]
        self.assertEqual(result["within_joint_limit"], 1)
        self.assertAlmostEqual(result["best"]["lost"]["x"]["joint_gain"], .2)
        for key in ("max_joint_gain", "omitted_ratio"):
            (data if key == "omitted_ratio" else search)[key] = -1
            with self.assertRaisesRegex(ValueError, key):
                run(data, "modal_design")

    def test_sampling_against_csv_refits(self):
        from scipy.linalg import expm
        from benchmarks.sensor_reconstruction import study
        data = study()
        data.pop("readings_m")
        times = [0., .003, .014, .022, .039, .055, .067, .077]
        windows = data["ringdown"]["windows_s"]
        n = np.arange(len(windows))
        data["window_correlation"] = (.6**abs(n[:, None]-n)).tolist()
        data["fit_baseline"] = "constant"
        case = dict(frequency_scale=1.03, damping_ratio=.05, sample_times_s=times)
        data["parameter_cases"] = dict(sampled=case)
        design = run(data, "modal_design")["layouts"]["pair"]["parameter_bias"]["sampled"]
        w = np.sqrt(4000)
        a = w*np.array([[0., 1.], [-1.03**2, -.1*1.03]])
        response = np.array([expm(a*t)[0] for t in times])
        actual = np.array([np.linalg.solve(a, expm(a*t)-expm(a*s))[0]/(t-s)
                           for s, t in windows])
        errors = []
        for column in response.T:
            logs = {}
            for key, values in (("x", column), ("y", np.zeros_like(column))):
                logs[key] = dict(source="synthetic", raw_unit="m", time_column="t",
                                 value_column="x", seconds_per_tick=1., m_per_unit=1.,
                                 zero_raw=0., clock_offset_s=0.,
                                 csv_text="t,x\n"+"\n".join(f"{t},{x}" for t, x in zip(times, values)))
            fit = run(dict(data, sensor_logs=logs), "modal_design")["layouts"]["pair"]["fit"]
            errors.append(fit["channels"]["x"]["predicted_m"])
        expected = np.linalg.norm(np.array(errors).T-actual, axis=1).max()/np.sqrt(20)
        self.assertAlmostEqual(design["peak_error_per_sqrt_kg"]["x"], expected)
        for grid in ([], times[:-1], times[1:], [-.1]+times, [0.]+times):
            case["sample_times_s"] = grid
            with self.assertRaisesRegex(ValueError, "sample_times_s"):
                run(data, "modal_design")

    def test_filter_release_against_augmented_exponential(self):
        from scipy.linalg import expm
        from os_physics.modal_design import _sampling_grid, _sample_moments
        grid = np.array([0., .001, .004, .007, .013])
        windows = [[0., .004], [.004, .013]]
        for cutoff in (.001, 10., 2000.):
            a = 2*np.pi*cutoff
            w = np.sqrt(4000)
            matrix = np.array([[0, w, 0], [-w, -.06*w, 0], [a, 0, -a]])
            init = np.array([[1, 0], [0, 1], [1, 0]])
            values = np.array([expm(matrix*t)[2] @ init for t in grid])
            expected = []
            for i in (0, 2):
                v = values[i:i+3]
                dt = np.diff(grid[i:i+3])
                expected.append(dt @ (v[1:]+v[:-1])/(2*dt.sum()))
            out, _ = _sample_moments(np.array([w/(2*np.pi)]), 1., .03, _sampling_grid(windows, grid),
                                     cutoff, 0., 0., 0., 0.)
            np.testing.assert_allclose(out[:, 0], expected, atol=2.e-13)

    def test_lowpass_grid_required(self):
        params = dict(frequency_scale=1., damping_ratio=.01)
        data = dict(self.data, ringdown=dict(windows_s=[[0., .01], [.01, .02]], damping_ratio=.01),
                    parameter_cases=dict(trial=params))
        for cutoff in (1., False, 0., -1., np.inf):
            params["lowpass_Hz"] = cutoff
            with self.assertRaisesRegex(ValueError, "lowpass_Hz"):
                run(data, "modal_design")
            params["sample_times_s"] = [0., .01, .02]

    def test_skew_filter_joint_refits(self):
        from benchmarks.sensor_reconstruction import study
        from scipy.linalg import expm
        data = study()
        data.pop("readings_m")
        data["layouts"]["pair"] = ["sum", "x", "y"]
        cov = np.eye(4)
        cov[0, 2] = cov[2, 0] = .6
        data["noise_m2"]["covariance"] = cov.tolist()
        times = np.arange(0, 77, 2)*.001
        offsets = {"x": .003, "sum": .001}
        data["parameter_cases"] = dict(timed=dict(
            frequency_scale=1., damping_ratio=.02, sample_times_s=times.tolist(),
            lowpass_Hz=20., sample_skew_s=offsets))
        bias = run(data, "modal_design")["layouts"]["pair"]["parameter_bias"]["timed"]
        w, a = np.sqrt(4000), 2*np.pi*20.
        matrix = np.array([[0, w, 0], [-w, -.04*w, 0], [a, 0, -a]])
        init = np.array([[1, 0], [0, 1], [1, 0]])
        windows = data["ringdown"]["windows_s"]
        motion = matrix[:2, :2]
        means = np.array([np.linalg.solve(motion, expm(motion*t)-expm(motion*s))[0]/(t-s)
                          for s, t in windows])
        errors = []
        for state in np.eye(4):
            x, y = state.reshape(2, 2)
            logs = {}
            for key, q in (("sum", (x+y)/np.sqrt(2)), ("x", x), ("y", y)):
                values = [expm(matrix*(t+offsets.get(key, 0.)))[2] @ init @ q for t in times]
                logs[key] = dict(source="synthetic", raw_unit="m", time_column="t",
                                 value_column="x", seconds_per_tick=1., m_per_unit=1.,
                                 zero_raw=0., clock_offset_s=0.,
                                 csv_text="t,x\n"+"\n".join(f"{t},{v}" for t, v in zip(times, values)))
            fit = run(dict(data, sensor_logs=logs), "modal_design")["layouts"]["pair"]["fit"]
            errors.append(fit["channels"]["difference"]["predicted_m"]-means @ (x-y)/np.sqrt(2))
        expected = np.linalg.norm(np.array(errors).T, axis=1).max()/np.sqrt(20)
        self.assertAlmostEqual(bias["peak_error_per_sqrt_kg"]["difference"], expected)
        for spec in ({"x": -.001}, {"z": 0.}, {"x": np.nan}, {}):
            data["parameter_cases"]["timed"]["sample_skew_s"] = spec
            with self.assertRaisesRegex(ValueError, "sample_skew_s"):
                run(data, "modal_design")

    def test_drift_and_electronics_by_direct_gls(self):
        from scipy.linalg import expm
        times = np.arange(9)*.013
        windows = np.column_stack((times[:-1], times[1:]))
        idx = np.arange(len(windows))
        corr = .4**abs(idx[:, None]-idx)
        params = dict(frequency_scale=1., damping_ratio=.02, sample_times_s=times.tolist(),
                      sample_drift_ppm={"x": -700}, sample_std_m={"x": 2., "y": 3.})
        data = dict(self.data, parameter_cases=dict(adc=params), fit_baseline="constant",
                    ringdown=dict(windows_s=windows.tolist(), damping_ratio=.02),
                    window_correlation=corr.tolist(), omitted_ratio=.1, state_budget_m_sqrt_kg=4.)
        row = run(data, "modal_design")["layouts"]["axes"]
        case = row["parameter_bias"]["adc"]
        w = np.sqrt(4000)
        matrix = w*np.array([[0, 1], [-1, -.04]])
        design = np.array([np.linalg.solve(matrix, expm(matrix*b)-expm(matrix*a))[0]/(b-a)
                           for a, b in windows])
        train = np.column_stack((design, np.ones(len(windows))))
        weight = np.linalg.inv(corr)
        estimator = np.linalg.solve(train.T @ weight @ train, train.T @ weight)[:2]
        # Unit sample impulses affect both adjacent exposures.
        average = .5*(np.eye(9)[:-1]+np.eye(9)[1:])
        adc_var = 20*(2**2+3**2)*np.linalg.norm(estimator @ average)**2
        base_var = 2*20*np.trace(estimator @ corr @ estimator.T)
        bias = max(np.linalg.norm(estimator @ average @ np.array(
            [expm(matrix*t*rate)[0] for t in times])-np.eye(2), ord=2)
                   for rate in (1., .9993))
        self.assertAlmostEqual(case["adc_rms_m_sqrt_kg"]**2, adc_var)
        self.assertAlmostEqual(case["joint_gain"], bias)
        self.assertAlmostEqual(row["worst_rms_m_sqrt_kg"]**2, adc_var+base_var+(4*bias)**2)
        for key, value in [("sample_std_m", -1.), ("sample_drift_ppm", -1.e6)]:
            old = params[key]
            params[key] = {"x": value}
            with self.assertRaisesRegex(ValueError, key):
                run(data, "modal_design")
            params[key] = old
        with self.assertRaisesRegex(ValueError, "state_budget_m_sqrt_kg"):
            run(dict(data, omitted_ratio=None), "modal_design")

    def test_adc_changes_loss_ranking(self):
        from benchmarks.clock_noise import study
        for noise, use in [(0., True), (10., False)]:
            best = run(study(-500., noise), "modal_design")["redundancy"]["best"]
            self.assertEqual("right" in best["channels"], use)
            self.assertAlmostEqual(best["worst_rms_m_sqrt_kg"], max(
                row["worst_rms_m_sqrt_kg"] for row in [best["intact"], *best["lost"].values()]),
                delta=1.e-18)

    def test_two_point_jitter_by_direct_enumeration(self):
        from itertools import product
        from scipy.linalg import expm
        t = np.array([.005, .017, .029, .041])
        windows = np.column_stack((t[:-1], t[1:]))
        settings = dict(frequency_scale=1., damping_ratio=.02, sample_times_s=t.tolist(),
                        lowpass_Hz=17., shared_jitter_s=.001, channel_jitter_s={"xz": .002})
        data = dict(self.data, layouts=dict(all=["x", "y", "xz"]), omitted_ratio=.4,
                    parameter_cases=dict(trial=settings),
                    ringdown=dict(windows_s=windows.tolist(), damping_ratio=.02))
        row = run(data, "modal_design")["layouts"]["all"]["parameter_bias"]["trial"]
        # Explicit shear x,y and axial z coordinate basis. The mass scaling
        # cancels between the synthesized projection and the fitted design.
        shear = np.sqrt(4000)
        axial = np.sqrt(12000)
        directions = np.array([[1, 0, 0], [0, 1, 0], [1/np.sqrt(2), 0, 1/np.sqrt(2)]])
        matrix = shear*np.array([[0., 1.], [-1., -.04]])
        mean = np.array([np.linalg.solve(matrix, expm(matrix*b)-expm(matrix*a))[0]/(b-a)
                         for a, b in windows])
        estimator = np.linalg.pinv(np.kron(mean, directions[:, :2]))
        estimator = estimator[[0, 2, 1, 3]]
        rate = 2*np.pi*17
        init = np.array([[1., 0.], [0., 1.], [1., 0.]])

        def filtered(w, instant):
            mat = np.array([[0., w, 0.], [-w, -.04*w, 0.], [rate, 0., -rate]])
            return expm(mat*instant)[2] @ init

        records = []
        for time in t:
            rows = []
            for shared, local in product((-.001, .001), (-.002, .002)):
                signals = []
                for i, direction in enumerate(directions):
                    instant = time+shared+(local if i == 2 else 0.)
                    signals.append(np.concatenate([c*filtered(w, instant) for c, w in
                                                   zip(direction, (shear, shear, axial))]))
                rows.append(signals)
            records.append(rows)
        errors = []
        for indices in product(range(4), repeat=len(t)):
            samples = np.array([records[i][j] for i, j in enumerate(indices)])
            exposures = .5*(samples[1:]+samples[:-1])
            error = estimator @ exposures.reshape(-1, 6)-np.eye(4, 6)
            error[:, 4:] *= .4
            errors.append(error)
        average = np.mean(errors, axis=0)
        self.assertAlmostEqual(row["mean_joint_gain"], np.linalg.norm(average, 2))
        for label, matrices in (("joint_gain", errors), ("jitter_gain", errors-average)):
            gain = np.linalg.norm(np.vstack(matrices), 2)/np.sqrt(len(errors))
            self.assertAlmostEqual(row[label], gain)
        # Shift exposure boundaries within each sampling interval. Integrate
        # the line through its endpoints at the shifted midpoint.
        settings["exposure_windows_s"] = [[a+.003, b-.001] for a, b in windows]
        for rho in (-1., -.6, .5, 1.):
            settings["jitter_correlation"] = rho
            trial = run(data, "modal_design")["layouts"]["all"]["parameter_bias"]["trial"]
            gram = np.zeros((6, 6))
            for indices in product(range(4), repeat=len(t)):
                signs = np.array(list(product((-1., 1.), repeat=2)))[list(indices)]
                probability = .25*np.prod((1.+rho*signs[1:]*signs[:-1])/2)
                samples = np.array([records[i][j] for i, j in enumerate(indices)])
                exposures = (5*samples[:-1]+7*samples[1:])/12
                error = estimator @ exposures.reshape(-1, 6)-np.eye(4, 6)
                error[:, 4:] *= .4
                gram += probability*(error.T @ error)
            self.assertAlmostEqual(trial["joint_gain"], np.sqrt(np.linalg.eigvalsh(gram)[-1]))
        for field, value in (("jitter_correlation", 1.1), ("exposure_windows_s", windows[:2].tolist())):
            old = settings[field]
            settings[field] = value
            with self.assertRaisesRegex(ValueError, field):
                run(data, "modal_design")
            settings[field] = old
        for bad in (-.1, .005, .01):
            settings["shared_jitter_s"] = bad
            with self.assertRaisesRegex(ValueError, "jitter"):
                run(data, "modal_design")

    def test_skipped_ticks_preserve_clock_correlation(self):
        from os_physics.modal_design import _sampling_grid, _clock_gram
        _, _, used = _sampling_grid([[0., 1.], [4., 5.]], np.arange(6.))
        np.testing.assert_array_equal(used, [0, 1, 4, 5])
        effect = np.arange(24.).reshape(4, 2, 3)
        for rho in (-.8, .75):
            corr = rho**abs(used[:, None]-used)
            expected = np.einsum("sik,st,til->kl", effect, corr, effect)
            actual = _clock_gram(effect.copy(), rho**np.diff(used))
            np.testing.assert_allclose(actual, expected)

    def test_trigger_joint_averages_by_direct_paths(self):
        from scipy.linalg import expm
        from itertools import product
        t = np.array([.005, .017, .029, .041])
        windows = np.column_stack((t[:-1]+.002, t[1:]-.003))
        trigger = dict(sample=.0009, open=.001, close=-.0002)
        settings = dict(frequency_scale=1., damping_ratio=.02, sample_times_s=t.tolist(),
                        shared_jitter_s=.001, jitter_correlation=.4, trigger_s=trigger,
                        sample_std_m={"x": 1., "y": 2.})
        data = dict(self.data, layouts=dict(pair=["x", "y"]), omitted_ratio=.4,
                    parameter_cases=dict(trial=settings),
                    ringdown=dict(windows_s=windows.tolist(), damping_ratio=.02))
        row = run(data, "modal_design")["layouts"]["pair"]["parameter_bias"]["trial"]
        # The two shear coordinates see the same time map. Enumerate all
        # trigger and clock signs on one coordinate, including shifted edges.
        matrix = np.sqrt(4000)*np.array([[0., 1.], [-1., -.04]])
        nominal = np.array([np.linalg.solve(matrix, expm(matrix*b)-expm(matrix*a))[0]/(b-a)
                            for a, b in windows])
        estimator = np.linalg.pinv(nominal)
        gram = np.zeros((2, 2))
        contrast = np.zeros((2, 2))
        adc = 0.
        for sign in (-1., 1.):
            midpoint = windows.mean(axis=1)+sign*.0004
            fraction = (midpoint-t[:-1])/np.diff(t)
            weights = (1-fraction[:, None])*np.eye(4)[:-1]+fraction[:, None]*np.eye(4)[1:]
            adc += .5*20*(1.+4.)*np.linalg.norm(estimator @ weights)**2
            for signs in product((-1., 1.), repeat=len(t)):
                p = .25*np.prod((1+.4*np.array(signs[:-1])*signs[1:])/2)
                instants = t+.0009*sign+.001*np.array(signs)
                values = np.array([expm(matrix*s)[0] for s in instants])
                error = estimator @ weights @ values-np.eye(2)
                contrast += p*sign*error
                gram += p*(error.T @ error)
        self.assertAlmostEqual(row["joint_gain"], np.sqrt(np.linalg.eigvalsh(gram)[-1]))
        self.assertAlmostEqual(row["trigger_gain"], np.linalg.norm(contrast, 2))
        self.assertAlmostEqual(row["adc_rms_m_sqrt_kg"], np.sqrt(adc))
        for bad in ({}, dict(trigger, open=.02), dict(trigger, sample=True)):
            settings["trigger_s"] = bad
            with self.assertRaises(ValueError):
                run(data, "modal_design")
