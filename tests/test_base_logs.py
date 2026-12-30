import unittest

import numpy as np

from benchmarks.base_logs import request
from os_physics.project import run, record, replay


class BaseLogs(unittest.TestCase):
    def test_preserve_unequal_record_knots(self):
        case = request(1)
        gauges = run(case, "base_gauges")
        response = gauges["response"]
        self.assertEqual(gauges["local_times_s"], response["times_s"])
        self.assertEqual(len(response["times_s"]), 6)
        np.testing.assert_allclose(response["times_s"], [0, .007, .011, .020, .040, .1])
        acquisition = response["acquisition"]
        self.assertEqual(acquisition["logs"]["side"]["pattern"], [1., 0., 0.])
        np.testing.assert_allclose(acquisition["velocity_change_m_s"], [-.004, 0., .010])
        explicit = dict(case, times_s=response["times_s"], base_m_s2=response["base_m_s2"])
        del explicit["acceleration_logs"]
        self.assertEqual(gauges["gauges"], run(explicit, "base_gauges")["gauges"])
        for data in (case, explicit):
            del data["gauges"], data["pairs"]
            data["observe"] = [3]
        self.assertEqual(run(case, "sparse_history")["relative_m"],
                         run(explicit, "sparse_history")["relative_m"])

    def test_ramp_and_archive(self):
        case = request(1)
        del case["gauges"], case["pairs"], case["acceleration_logs"]["side"]
        case["acceleration_logs"]["axial"]["csv_text"] = "tick,raw\n0,10\n50,15\n100,20\n"
        result = run(case, "base_history")
        t = np.array([0., .05, .1])
        w = np.sqrt(12000.)
        np.testing.assert_allclose(np.array(result["relative_m"])[:, 3, 2],
                                   -2.5*(t-np.sin(w*t)/w)/w**2, atol=1e-16)
        archive = record(case, analysis="base_history", source="synthetic", revision="test",
                         readings={"relative_m/2/3/2": dict(unit="m", absolute=1e-14)})
        self.assertTrue(replay(archive)["within"])
        archive["case"]["acceleration_logs"]["axial"]["m_s2_per_unit"] *= 2
        self.assertFalse(replay(archive)["within"])

    def test_reject_missing_coverage_and_double_drive(self):
        for change in (dict(max_gap_s=.04), dict(clock_offset_s=.0001), dict(pattern=[1., 0.])):
            case = request(1)
            case["acceleration_logs"]["axial"].update(change)
            with self.assertRaises(ValueError):
                run(case, "base_gauges")
        with self.assertRaises(ValueError):
            run(dict(request(1), base_m_s2=[[0]*3]*2), "base_gauges")
