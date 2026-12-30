import json
from pathlib import Path
import unittest

import numpy as np
from scipy.linalg import expm
from os_physics import solve


def example():
    return json.loads((Path(__file__).parents[1]/"examples/fin_loaded.json").read_text())


class LoadedFin(unittest.TestCase):
    def test_sum_and_difference(self):
        probe = dict(span_m=[0., 1.], capacity_J_K=1., contact_W_K=1., lead_W_K=1.)
        for t in (1e-5, .5, 1e4):
            result = solve(dict(kind="fin_loaded", length_m=1., axial_W_m_K=1.,
                                capacity_J_m_K=1., side_W_m_K=1., cells=1, probes=[probe],
                                times_s=[0., t], power_W=[1.]))
            bead = result["probes"][0]
            total = -np.expm1(-t)
            difference = -np.expm1(-3*t)/3
            self.assertAlmostEqual(bead["bead_K"][1], .5*(total-difference), places=14)
            self.assertAlmostEqual(bead["exposure_K"][0],
                                   .5*(1-total/t-(1-difference/t)/3), places=14)

    def test_partial_cell_contact(self):
        # One quarter on the left, three quarters on the right.
        probe = dict(span_m=[.75, 1.75], capacity_J_K=3., contact_W_K=4., lead_W_K=.5)
        case = dict(kind="fin_loaded", length_m=2., axial_W_m_K=2., capacity_J_m_K=2.,
                    side_W_m_K=1., cells=2, probes=[probe], times_s=[0., 1., 1.4],
                    power_W=[2., -.5])
        result = solve(case)["probes"][0]
        matrix = np.zeros((5, 5))
        matrix[:3, :3] = [[-2., 1., .5], [1., -3., 1.5], [1/3, 1., -1.5]]
        matrix[3, 2] = 1.
        x = np.array([0., 0., 0., 0., 1.])
        for i, (p, dt) in enumerate(zip(case["power_W"], (1., .4))):
            matrix[0, 4] = p/2
            x[3] = 0.
            x = expm(matrix*dt)@x
            self.assertAlmostEqual(x[2], result["bead_K"][i+1], places=13)
            self.assertAlmostEqual(x[3]/dt, result["exposure_K"][i], places=13)

    def test_cross_loading_and_return(self):
        case = example()
        case["cells"] = 150
        result = solve(case)
        np.testing.assert_allclose(result["rod_residual_J"], 0, atol=1e-10)
        for p in result["probes"]:
            np.testing.assert_allclose(p["residual_J"], 0, atol=1e-10)
        far = result["probes"][1]
        self.assertLess(far["contact_J"][-1], 0)
        case["probes"][0]["lead_W_K"] = 0.
        self.assertGreater(solve(case)["probes"][1]["exposure_K"][1]-far["exposure_K"][1], .019)

    def test_inputs(self):
        case = example()
        for key, val in [("times_s", [0, 1, 0]), ("power_W", [1]),
                         ("cells", 1.5), ("side_W_m_K", 0), ("probes", [])]:
            with self.assertRaises(ValueError):
                solve(dict(case, **{key:val}))
        for key, val in [("span_m", [.1,.16]), ("capacity_J_K", -1),
                         ("contact_W_K", 0), ("lead_W_K", -1)]:
            with self.assertRaises(ValueError):
                solve(dict(case, probes=[dict(case["probes"][0], **{key:val})]))
