import unittest

import numpy as np

from benchmarks.axial_defect import BETA, H
from benchmarks.axial_release_order import study
from benchmarks.shoe_axial_flux import detached


class ReleaseOrder(unittest.TestCase):
    def test_order_and_tangent(self):
        r = study()
        self.assertEqual(r["before"], [[0,1], [0,2], [1,2]])
        # Independent infinitesimal-delay check. Integrate the changing
        # contact tangent forward, dropping each unloaded row in turn.
        mean, tip = detached(np.array([6.]))
        hot, cold = np.array(r["hot_K"]), np.array(r["cold_K"])
        c = (hot-300)/20
        temperatures = 300+c*(mean[0]-300)
        face = 300+c*(tip[0]-300)
        matrix = H-np.diag(400*BETA*temperatures)
        forces = np.linalg.solve(matrix, 80*(hot-face))*r["delay_s"]
        low, high = np.array(r["peak_N"]).T
        self.assertTrue(np.all((forces > low) & (forces < high)))
        t = 0.
        active = [0,1,2]
        while active:
            rates = np.linalg.solve(matrix[np.ix_(active, active)], 80*(face-cold)[active])
            i = np.argmin(forces[active]/rates)
            step = forces[active[i]]/rates[i]
            t += step
            forces[active] -= rates*step
            a, b = r["after_switch_s"][active.pop(i)]
            self.assertTrue(a < t < b)

    def test_mirror_and_tie(self):
        r = study(hot_K=[316.,318.,320.], cold_K=[298.,294.,280.])
        self.assertEqual(r["before"], [[1,0], [2,0], [2,1]])
        self.assertEqual(study(hot_K=[320]*3, cold_K=[290]*3)["before"], [])
        with self.assertRaises(ValueError):
            study(delay_s=-1e-6)

    def test_gap_tolerance(self):
        from benchmarks.axial_release_order import common
        r = common([-.01, .01])
        self.assertEqual(r["before"], [[0,1], [0,2], [1,2]])
        for a, b in r["entry_relative_to_6s_s"]:
            self.assertLess(a, 0)
            self.assertGreater(b, 0)
        reversed_pair = study(gap_vertices_pm=[[.2]*3])
        self.assertIn([2,1], reversed_pair["before"])
        self.assertNotIn([1,2], common([0., .2], 4)["before"])
        with self.assertRaises(ArithmeticError):
            study(gap_vertices_pm=[[1.]*3])
        with self.assertRaises(ValueError):
            common([.01, -.01])
