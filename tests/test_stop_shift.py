from itertools import combinations
import json
from pathlib import Path
import unittest

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from os_physics import solve


class StopShift(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/stop_shift.json").read_text())

    def test_one_free_vertex(self):
        def balance(u):
            a = min(9.e-6/u, 1.)
            return 1.e4*u+5.e6*u*(1.-a)**3*(1.+a)/6-.1

        target = brentq(balance, 8.e-6, 11.e-6, xtol=1.e-18)
        for subdivisions in range(4):
            self.case["stops"][0]["subdivisions"] = subdivisions
            out = solve(self.case)
            row = out["stop_shift"]["readings"]["extension"]
            patch, = out["stop_shift"]["equilibrium"]
            ratio = 1.-9.e-6/target
            for key, reference in (("active_area_m2", 5.e-5*ratio**2),
                                   ("normal_force_N", -5.e6*target*ratio**3/3),
                                   ("energy_J", 5.e6*target**2*ratio**4/12)):
                lo, hi = patch[key]
                self.assertLess(lo, reference)
                self.assertGreater(hi, reference)
            self.assertLess(abs(row["computed_m"]-target), row["radius_m"])
            lo, hi = row["secant_m"]
            self.assertLess(lo, target)
            self.assertGreater(hi, target)
            self.assertLess(hi-lo, row["radius_m"])
            self.assertAlmostEqual(abs(balance(row["computed_m"]))/1.e4, row["radius_m"], places=16)
        self.case["stops"][0].update(clip_P1=True, subdivisions=0)
        clipped = solve(self.case)["stop_shift"]["readings"]["extension"]
        self.assertAlmostEqual(target, clipped["computed_m"], places=16)

    def test_quadratic_edge(self):
        # phi=4*t*s at barycentric t,s. Integrate the pressure times
        # phi analytically in s then adaptively in t.
        def balance(u):
            gap = 9.e-6
            half = .5*np.sqrt(1.-gap/u)

            def force(t):
                a, b = gap/(4*t*u), 1.-t
                return 4*t*(4*u*t*(b**3-a**3)/3-gap*(b**2-a**2)/2)
            return 3.2e4*u+1.e7*quad(force, .5-half, .5+half, epsabs=1.e-18)[0]-.4

        target = brentq(balance, 9.e-6, 13.e-6, xtol=1.e-18)
        fixed = [[i, j, k] for i, j in combinations(range(4), 2) for k in range(3)
                 if (i, j, k) != (0, 1, 0)]
        self.case.update(order=2, fixed=list(range(12)), loads_N=None, midpoint_axes=fixed,
                         midpoint_loads_N=[[[0, 1], [.4, 0, 0]]], stop_observations=dict(edge=[[12, 1]]))
        for depth in (1, 6):
            row = solve(dict(self.case, stop_bounds_depth=depth))["stop_shift"]
            edge = row["readings"]["edge"]
            self.assertGreater(row["strip_allowance_sqrtJ"], 0.)
            self.assertLess(edge["secant_m"][0], target)
            self.assertGreater(edge["secant_m"][1], target)
            self.assertLess(abs(edge["computed_m"]-target), edge["radius_m"])
        # Refining only the diagnostic cannot cure a coarse equilibrium.
        self.assertGreater(edge["radius_m"], 6.e-6)
        self.case["stops"][0]["subdivisions"] = 1
        report = solve(dict(self.case, stop_bounds_depth=6, stop_secant_segments=3))["stop_shift"]
        refined = report["readings"]["edge"]
        half = .5*np.sqrt(1.-9.e-6/target)
        area = 1.e-4*quad(lambda t: 1.-t-9.e-6/(4*t*target), .5-half, .5+half)[0]
        lo, hi = report["equilibrium"][0]["active_area_m2"]
        self.assertLess(lo, area)
        self.assertGreater(hi, area)
        lo, hi = report["local"]["equilibrium"][0]["active_area_m2"]
        self.assertLess(lo, area)
        self.assertGreater(hi, area)
        self.assertLess(abs(refined["computed_m"]-target), refined["radius_m"])
        self.assertLess(refined["radius_m"], 6.e-6)

    def test_no_motion_and_bad_terms(self):
        self.case["fixed"] = list(range(12))
        row = solve(self.case)["stop_shift"]
        self.assertEqual(row["bound_sqrtJ"], 0.)
        for terms in ([], [[12, 1]], [[1, True]], [[1, 2, 3]]):
            with self.assertRaises(ValueError):
                solve(dict(self.case, stop_observations=dict(x=terms)))
        with self.assertRaises(ValueError):
            solve(dict(self.case, stop_bounds_depth=None))

    def test_bilateral_stiffness_and_rest(self):
        # Double both detached stiffness and drive, leaving nominal travel fixed.
        original = solve(self.case)["stop_shift"]["readings"]["extension"]
        self.case["stops"].append(dict(faces=[[1, 2, 3]], normal=[1, 0, 0], rest_m=5.e-6,
                                       stiffness_N_m3=float(6.e4/(np.sqrt(3)*5.e-5))))
        updated = solve(self.case)["stop_shift"]["readings"]["extension"]
        self.assertAlmostEqual(original["computed_m"], updated["computed_m"], places=16)
        self.assertAlmostEqual(original["radius_m"]/2, updated["radius_m"], places=16)

    def test_secant_with_two_coordinates(self):
        self.case["fixed"].remove(6)
        self.case["loads_N"][2][0] = .025
        self.case["stops"][0]["gap_m"] = 6.e-6
        self.case["stop_observations"].update(difference=[[3, 1], [6, -1]], side=[[6, 1]])
        sampled = solve(self.case)["stop_shift"]["readings"]
        self.case["stops"][0]["clip_P1"] = True
        exact = solve(self.case)["stop_shift"]["readings"]
        for name, row in sampled.items():
            target = exact[name]["computed_m"]
            self.assertLess(row["secant_m"][0], target)
            self.assertGreater(row["secant_m"][1], target)

    def test_local_contact_after_missed_sampling(self):
        coarse = solve(dict(self.case, stop_secant_segments=4))["stop_shift"]
        fine = solve(dict(self.case, stop_secant_segments=8))["stop_shift"]
        self.assertEqual(coarse["equilibrium"], fine["equilibrium"])
        self.assertEqual(coarse["local"]["equilibrium"][0]["active_area_m2"][0], 0.)
        patch = fine["local"]["equilibrium"][0]
        self.assertGreater(patch["active_area_m2"][0], 0.)
        self.case["stops"][0]["clip_P1"] = True
        target = solve(self.case)["stop_resultants"][0]
        for key in ("active_area_m2", "normal_force_N", "energy_J"):
            self.assertLess(patch[key][0], target[key])
            self.assertGreater(patch[key][1], target[key])
        with self.assertRaises(ValueError):
            solve(dict(self.case, stop_secant_segments=0))

    def test_gap_uncertainty_rebalances(self):
        nominal = solve(self.case)["stop_resultants"]
        for error in (1.e-8, 5.e-8):
            out = solve(dict(self.case, stop_gap_errors_m=[error], stop_secant_segments=8))
            self.assertEqual(out["stop_resultants"], nominal)
            report = out["stop_shift"]
            local = report["local"]
            self.assertLess(local["gap_allowance_sqrtJ"], report["gap_allowance_sqrtJ"])
            self.assertEqual(local["equilibrium"][0]["active_area_m2"][0] > 0., error == 1.e-8)
            for offset in np.linspace(-error, error, 5):
                stop = dict(self.case["stops"][0], gap_m=float(9.e-6+offset), clip_P1=True)
                ref = solve(dict(self.case, stops=[stop]))
                value = ref["displacement_m"][1][0]
                for limits in (report, local, report["shared"]):
                    lo, hi = limits["readings"]["extension"]["secant_m"]
                    self.assertLess(lo, value)
                    self.assertGreater(hi, value)
                    for key in ("active_area_m2", "normal_force_N", "energy_J"):
                        target = ref["stop_resultants"][0][key]
                        lo, hi = limits["equilibrium"][0][key]
                        self.assertLess(lo, target)
                        self.assertGreater(hi, target)
        for errors in ([], [1.e-5], [True], [-1.], [np.nan]):
            with self.assertRaises(ValueError):
                solve(dict(self.case, stop_gap_errors_m=errors))

    def test_shared_offset_cancellation(self):
        from scipy.sparse import csr_matrix, eye
        from os_physics._stop_shift import _gap_response, _local_compliance

        # Two faces with opposing responses to a rigid coordinate.
        t = csr_matrix(np.r_[np.ones(6), -np.ones(6)][:, None])
        matrices = [eye(6, format="csr")]*2
        compliance, transfer = _local_compliance(eye(1), t, matrices, matrices)
        g = np.ones(1)
        width = compliance(g)[1]
        shared = _gap_response([0, 0], [1.], transfer)
        separate = _gap_response([0, 1], [1., 1.], transfer)
        self.assertEqual(shared(g, width, None), 0.)
        self.assertAlmostEqual(separate(g, width, None), 12./13)
        self.assertAlmostEqual(shared(g, width, 0), 1.)

    def test_intermediate_stiffness(self):
        from scipy.sparse import csr_matrix, eye
        from os_physics._stop_shift import _gap_response, _local_compliance

        t = np.array([[1., -1.], [.4, 0.], [0., 1.], [.6, -.5], [1., 1.], [1., -.3]])
        g = np.array([.6, -.2])
        h = np.array([[2., -.1], [-.1, .5]])
        compliance, transfer = _local_compliance(csr_matrix(h), csr_matrix(t),
                                                 [.3*eye(6)], [1.5*eye(6)])
        response = _gap_response([0], [.1], transfer)
        for scale in (np.linspace(.3, 1.5, 6), np.full(6, .3), np.full(6, 1.5)):
            u = np.linalg.solve(h+t.T @ (scale[:, None]*t), t.T @ (.1*scale))
            for index in (0, None):
                exact = g @ u-(.1 if index == 0 else 0.)
                self.assertLess(abs(exact), response(g, compliance(g)[1], index))
