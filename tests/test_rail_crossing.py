import unittest

import numpy as np

from benchmarks.rail_temperature import case
from os_physics import solve


class Crossing(unittest.TestCase):
    def test_split(self):
        for sign in (-1, 1):
            data = case(64, .001)
            data["slip_rule"] = "linear"
            if sign < 0:
                data["rail"]["nodes_m"] = [.01-v for v in data["rail"]["nodes_m"][::-1]]
            def step(x, y):
                return dict(support_m=[[x, y*sign, 0.]])
            data["steps"] = [step(0., 3e-6), step(2e-6, .010003), step(0., .002003)]
            a, b, c = solve(data)["history"]
            data["steps"].insert(1, step(1e-6, .005003))
            data["steps"].insert(3, step(1e-6, .006003))
            data["thermal"]["times_s"] = [0, 1, 1.5, 2, 2.5, 3]
            fine = solve(data)["history"]
            for idx, row in [(2, b), (4, c)]:
                for field in ("anchor_m", "force_N", "shear_Pa"):
                    np.testing.assert_allclose(row[field], fine[idx][field], atol=1.e-12)
                for field in ("slip_work_J", "slip_m"):
                    expected = np.array(fine[idx-1][field])+fine[idx][field]
                    np.testing.assert_allclose(row[field], expected, atol=1.e-15)
                rail = row["rail"]
                np.testing.assert_allclose(rail["temperature_K"], fine[idx]["rail"]["temperature_K"],
                                           atol=1.e-11, rtol=0.)
                expected = np.array(fine[idx-1]["rail"]["slip_work_J"])+fine[idx]["rail"]["slip_work_J"]
                np.testing.assert_allclose(rail["slip_work_J"], expected, atol=1.e-15)
                self.assertAlmostEqual(rail["stored_J"],
                                       .75*row["resultants"][0]["cumulative_slip_work_J"], places=14)
            self.assertAlmostEqual(sum(b["slip_work_J"]), 1.5*.005003, places=14)
            self.assertAlmostEqual(sum(c["slip_work_J"]), 1.5*.003997, places=14)
            self.assertEqual(b["resultants"][0]["shear_elastic_J"], 0.)
            self.assertAlmostEqual(c["resultants"][0]["shear_elastic_J"], 4.5e-6, places=15)
