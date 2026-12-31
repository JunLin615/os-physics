from unittest import TestCase

import numpy as np

from benchmarks.import_pads import request
from benchmarks.nonmatching import contact
from os_physics import solve
from os_physics.project import run


class TensorContact(TestCase):
    def test_series(self):
        case = contact(1, 2)
        case["thermal"]["conductivity_W_mK"] = [dict(
            axes=[[0,1,0], [-1,0,0], [0,0,1]], principal_W_mK=[5,20,8])]
        for kn, pressure in [(1e11, 1e5), (2.5e10, 2e5)]:
            case["patches"][0]["kn_Pa_m"] = kn
            row, = solve(case)["history"]
            flux = 30/(.02/20 + 1/(.01*pressure))
            np.testing.assert_allclose(row["pressure_Pa"], pressure)
            np.testing.assert_allclose(row["cell_flux_W_m2"], [[flux,0,0]]*30, atol=1e-8)
            self.assertAlmostEqual(sum(row["heat_out_W"]), flux*1e-4)

    def test_partial(self):
        job = request()
        job["bodies"]["cold"]["mesh"]["placement"]["origin_m"][1] += .004
        job["pairs"][0]["overlap_m2"] = 6e-5
        job["thermal"].update(conductivity_W_mK=dict(pad=[[10,2,0],[2,6,0],[0,0,3]]),
                              conductivity_law=dict(pad=dict(reference_K=300, range_K=[280,340],
                                                             slope_W_mK2=.05)))
        result = run(job, "import_contact")["result"]
        self.assertAlmostEqual(result["overlap"]["0"]["uncovered_a_m2"], 4e-5)
        row, = result["history"]
        self.assertGreater(row["thermal_newton_iterations"], 1)
        self.assertGreater(sum(row["heat_out_W"]), 0)
        self.assertAlmostEqual(row["balance_W"], 0)

    def test_transient(self):
        case = contact(1, 2)
        case["thermal"].update(conductivity_W_mK=[np.diag([10.,8.,6.]).tolist()],
                               capacity_law=dict(slope_J_m3K2=[1e4], reference_K=[300], range_K=[[280,340]]),
                               initial_K=[320]*8+[290]*18, fixed_K={}, capacity_J_m3K=[1e6],
                               times_s=[0,.1,2])
        case.update(steps=[{},{}], clip_heat=True)
        result = solve(case)
        for row in result["history"]:
            d = np.array(row["temperature_K"])-300
            volume = np.array(result["capacity_J_K"])/(1e6+1e4*(np.array(result["initial_K"])-300))
            self.assertAlmostEqual(volume @ (1e6*d+5e3*d*d), 12.5)
            self.assertAlmostEqual(row["imbalance_J"], 0)
        case["thermal"]["conductivity_W_mK"][0][1][1] = -2.
        with self.assertRaisesRegex(ValueError, "positive definite"):
            solve(case)
