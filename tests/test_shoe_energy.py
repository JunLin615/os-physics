import unittest

import numpy as np

from benchmarks.shoe_energy import compare
from benchmarks.cut_shoe import case
from os_physics import solve


class Energy(unittest.TestCase):
    def test_exact_uniform(self):
        coarse, fine = compare(2, True), compare(4, True)
        self.assertGreater(coarse["time_error_K"], 1.9*fine["time_error_K"])
        self.assertGreater(fine["time_error_K"], .03)
        self.assertLess(abs(fine["first_law_defect_J"]), 1e-10)
        self.assertGreater(fine["universe_entropy_J_K"], 0.)

    def test_work(self):
        result = compare(1)
        self.assertGreater(result["work_error_J"], 1e-9)
        self.assertLess(abs(result["first_law_defect_J"]-result["work_error_J"]), 1e-10)

    def test_fixed_endpoints(self):
        data = case(1, 1)
        data["thermal"]["fixed_K"] = dict(cold=[310., 300.], warm=[310., 300.])
        audit = solve(data)["fields"]["intervals"][0]["stop_feedback"]["energy_change"]
        self.assertAlmostEqual(audit["entropy_J_K"], 2*np.log(300/310)+56e-6*10)
        self.assertAlmostEqual(audit["helmholtz_J"], 2*(310*np.log(310/300)-10)-28e-6*100)
        self.assertAlmostEqual(audit["internal_J"], -20+28e-6*(310**2-300**2))
