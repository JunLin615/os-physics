import unittest
import numpy as np

from os_physics.sensor_log import reduce_logs
from os_physics.project import run


class Logs(unittest.TestCase):
    def setUp(self):
        self.trace = dict(source="synthetic", csv_text="t,x\n0,10\n1,12\n3,16\n9,28",
                          time_column="t", value_column="x", raw_unit="counts", zero_raw=10,
                          clock_offset_s=-.125, seconds_per_tick=.25, m_per_unit=-2.e-6)

    def test_nonuniform_and_partial(self):
        data = reduce_logs([[0., .25], [.375, .625]], {"x": dict(self.trace, max_gap_s=.5)})["x"]
        np.testing.assert_allclose(data["window_max_gap_s"], [.5, .5])
        np.testing.assert_allclose(data["readings_m"], [-4.e-6, -10.e-6])

    def test_reject_gaps_and_bad_data(self):
        for change in (dict(max_gap_s=.4), dict(clock_offset_s=.25), dict(seconds_per_tick=0),
                       dict(m_per_unit=0), dict(csv_text="t,x\n0,1\n0,2"),
                       dict(csv_text="t,x\n0,1\n2,nan"), dict(csv_text="t,x,x\n0,1,1\n1,2,2")):
            with self.assertRaisesRegex(ValueError, "sensor x"):
                reduce_logs([[0., .5]], {"x": dict(self.trace, **change)})

    def test_trace_to_unmeasured(self):
        from benchmarks.sensor_csv import logs, study
        ref = study()["readings_m"]["sum"]
        errors = []
        for step in (2., 1., .5):
            study_case = logs(step)
            study_case["sensor_logs"]["y"]["max_gap_s"] = step*.001
            result = run(study_case, "modal_design")
            prediction = result["layouts"]["pair"]["fit"]["channels"]["sum"]["predicted_m"]
            errors.append(max(abs(np.asarray(prediction)-ref)))
        np.testing.assert_allclose(np.array(errors[:-1])/errors[1:], 4., rtol=.01)
        with self.assertRaisesRegex(ValueError, "without readings_m"):
            run(dict(study_case, readings_m={}), "modal_design")

    def test_shared_samples_and_clock(self):
        record = dict(self.trace, uncertainty=dict(sample_std_raw=2, clock_std_s=.001))
        out = reduce_logs([[-.125, .125], [.125, .625]], {"x": record})["x"]
        # First two intervals share their boundary sample with weight 1/2.
        expected = (4.e-6)**2*np.array([[.5, .25], [.25, .5]]) + (16.e-6*.001)**2
        np.testing.assert_allclose(out["covariance_m2"], expected)
        np.testing.assert_allclose(out["clock_sensitivity_m_s"], 16.e-6)

    def test_clock_propagation_against_refits(self):
        from benchmarks.sensor_csv import logs
        case = logs(1.)
        idx = np.arange(len(case["ringdown"]["windows_s"]))
        case["window_correlation"] = (.7**abs(idx[:, None]-idx)).tolist()
        sensor = case["sensor_logs"]["y"]
        sensor["uncertainty"] = dict(clock_std_s=10.e-6)
        original = sensor["clock_offset_s"]

        def fit(shift):
            sensor["clock_offset_s"] = original+shift
            return run(case, "modal_design")["layouts"]["pair"]["fit"]["channels"]

        center, plus, minus = fit(0.), fit(1.e-6), fit(-1.e-6)
        for name, metric, key in [("sum", "prediction", "predicted_m"), ("y", "error", "error_m")]:
            measured = 5*(np.asarray(plus[name][key])-minus[name][key])
            total = np.array(center[name]["combined_"+metric+"_std_m"])
            nominal = np.array(center[name][metric+"_std_m"])
            np.testing.assert_allclose(total**2, nominal**2+measured**2, rtol=1.e-9)

    def test_anchor_integrals(self):
        import json
        from pathlib import Path
        from os_physics import solve
        case = json.loads(Path("examples/support_startup.json").read_text())
        del case["exposure"]
        log = dict(self.trace, csv_text="t,x\n0,0\n1,1\n3,0", zero_raw=0,
                   seconds_per_tick=.001, clock_offset_s=0., pattern=[0, 0, 1]*3,
                   m_s2_per_unit=1.)
        del log["m_per_unit"]
        case["transient"] = dict(times_s=[0, .003], acceleration_logs={"base": log})
        h = solve(case)["history"]
        self.assertEqual(h["times_s"], [0., .001, .003])
        data = h["acquisition"]
        # Unit triangle area times distance from its centroid to the end.
        self.assertAlmostEqual(h["anchor_m_s"][-1][2], .0015)
        exact = .0015*(.003-.004/3)
        self.assertAlmostEqual(h["anchor_m"][-1][2]-data["anchor_integration_error_m"][2], exact)
        np.testing.assert_allclose(data["velocity_change_m_s"], h["anchor_m_s"][-1])
        case["transient"]["support_m_s2"] = [[0]*9]*2
        with self.assertRaisesRegex(ValueError, "choose"):
            solve(case)

    def test_two_drives(self):
        from os_physics.sensor_log import acceleration_drive
        log = dict(self.trace, pattern=[1, 1], m_s2_per_unit=1)
        del log["m_per_unit"]
        pair = dict(a=log, b=dict(log, clock_offset_s=0, pattern=[1, -1]))
        drive = acceleration_drive([0, .5], pair, 2)
        np.testing.assert_allclose(drive["times_s"], [0, .125, .25, .5])
        np.testing.assert_allclose(drive["support_m_s2"], [[1, 1], [3, 1], [5, 1], [9, 1]])
        with self.assertRaisesRegex(ValueError, "coverage"):
            acceleration_drive([0, 4], pair, 2)
