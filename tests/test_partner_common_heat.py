import copy
import unittest

import numpy as np

from benchmarks.shoe_partner_common_heat import compare
import test_partner_temperature as fixtures


class CommonHeat(unittest.TestCase):
    @staticmethod
    def paths():
        fixtures.PressureHeating.setUpClass()
        a = copy.deepcopy(fixtures.PressureHeating.rows[0])
        a["partner"]["platen_xyz_m"][:, 1] += 1e-7
        b = copy.deepcopy(a)
        b["partner"]["platen_xyz_m"][:, 0] += 1e-6
        mid = copy.deepcopy(a)
        mid["partner"]["platen_xyz_m"][:, 0] += .5e-6
        return dict(original=[a, b, a], split=[a, mid, b, mid, a])

    def test_unload(self):
        # Each sampled spring has 1e5 Pa preload and releases
        # (1e5)^2/(2e12) J/m² over the final half of unloading.
        cases = compare(self.paths(), bins=2, share=.3, order=2)["cases"]
        for row in cases.values():
            self.assertAlmostEqual(row["work_J"], 5e-7, delta=1e-17)
            energy = np.asarray([t["source_J"] for t in row["history"]])
            np.testing.assert_allclose(energy.sum(axis=1), [0., 5e-7, 0., 0.], atol=1e-17)
            self.assertAlmostEqual(energy[:, :8].sum(), 1.5e-7, delta=1e-17)
            self.assertLess(abs(row["balance_J"]), 1e-20)
            self.assertLess(row["allocation_radius_J"], 1e-20)
        self.assertAlmostEqual(cases["original"]["shoe_out_J"], cases["split"]["shoe_out_J"],
                               delta=1e-20)

    def test_motion_has_uncertain_allocation(self):
        paths = self.paths()
        a, b = fixtures.PressureHeating.rows
        cases = compare({"moved": [a, b, a]}, bins=1, share=.5, order=2)["cases"]
        self.assertGreater(cases["moved"]["allocation_radius_J"], 0.)
        with self.assertRaises(ValueError):
            compare(paths, bins=1)
        with self.assertRaises(ValueError):
            compare(paths, rule="other")

    def test_transfer_support(self):
        from unittest.mock import patch

        from itertools import product

        def response(pair, radius):
            def trace(yz, faces, plate, *args, **kw):
                bias = pair[len(plate)-2]
                return dict(moving_platen_bins_J_m2=[[1.+bias, 1.-bias, 0., 0.]],
                            moving_radius_J_m2=[[radius, radius, 0., 0.]])
            with patch("benchmarks.shoe_partner_common_heat.trace", side_effect=trace):
                return compare({"original": self.paths()["original"]}, bins=1,
                               share=0., order=2)["cases"]["original"]

        # Two bins each have one independent zero-sum pair.
        centre = response([0., 0.], .5)
        delta = max(abs(response(p, 0.)["shoe_out_J"]-centre["shoe_out_J"])
                    for p in product([-.5, .5], repeat=2))
        self.assertGreater(delta, 1e-12)
        self.assertAlmostEqual(delta, centre["allocation_radius_J"], delta=1e-18)

    def test_subdivide_deposit_only(self):
        from benchmarks.shoe_partner_temperature import layout

        fixtures.PressureHeating.setUpClass()
        a, b = fixtures.PressureHeating.rows
        paths = {"fixed": [a, a, a], "shift": [a, b, a]}
        with self.assertRaises(ValueError):
            compare(paths, allocation=False)
        # On the outbound stroke each point slides after 0.2 um until
        # either 2 mm or the moving edge. Constant 0.2 MPa traction
        # gives an exact first moment on this six-point material rule.
        y = np.array([2, 5, 5, 1, 4, 1])*.01/6
        start = 2e-7
        stop = np.minimum(.002, y)
        work = 2e5*(stop-start)*1e-4/6
        mean = work @ (y-.5*(start+stop))/work.sum()
        sheet = layout(paths["shift"])[1]
        errors = []
        for count in (1, 16):
            report = compare(paths, bins=1, share=0., order=2, allocation=count)
            case = report["cases"]["shift"]
            pair, = report["pairs"]
            self.assertEqual(pair["reference"], "fixed")
            self.assertEqual(pair["path"], "shift")
            self.assertTrue(pair["excludes_zero"])
            self.assertEqual(pair["shoe_out_change_J"], case["shoe_out_J"])
            self.assertEqual(pair["independent_radius_J"], case["allocation_radius_J"])
            energy = np.array([d["source_J"] for d in case["history"]])
            if count == 1:
                totals = energy.sum(axis=1)
                radius = case["allocation_radius_J"]
            else:
                np.testing.assert_allclose(energy.sum(axis=1), totals, rtol=1e-13)
                self.assertLess(case["allocation_radius_J"], radius/5)
            q = energy[0, 8:]
            self.assertAlmostEqual(q.sum(), work.sum(), delta=1e-15)
            errors.append(abs(q @ sheet[:, 0]/q.sum()-mean))
        self.assertLess(errors[1], errors[0]/5)

    def test_exchange_at_identical_uncertain_deposits(self):
        self.check_exchange(0., strict=False)

    def test_strict_reduction_between_moving_paths(self):
        self.check_exchange(.001, strict=True)

    def check_exchange(self, reference_shift, strict):
        from fractions import Fraction
        from itertools import product
        from unittest.mock import patch

        fixtures.PressureHeating.setUpClass()
        a, b = fixtures.PressureHeating.rows
        paths = {"static": [a, a, a], "moving": [a, b, a]}
        if reference_shift:
            ref = copy.deepcopy(a)
            ref["partner"]["platen_xyz_m"][:, 1] += reference_shift
            paths = {"reference": [a, ref, a], "moving": [a, b, a]}

        def evaluate(bias, radius):
            def heat(yz, faces, plate, *args, **kw):
                d = bias[len(plate)-2]
                return dict(moving_platen_bins_J_m2=[[1.+d, 1.-d, 0., 0.]],
                            moving_radius_J_m2=[[radius, radius, 0., 0.]])
            with patch("benchmarks.shoe_partner_common_heat.trace", side_effect=heat):
                return compare(paths, bins=1, share=.3, order=2)

        # Perturb the same deposits on both histories. Forward replays at
        # the four vertices give the support of this two-bin rectangle.
        result = evaluate([0., 0.], .5)
        pair, = result["pairs"]
        out = pair["shoe_out_change_J"]
        extreme = max(abs(evaluate(p, 0.)["pairs"][0]["shoe_out_change_J"]-out)
                      for p in product([-.5, .5], repeat=2))
        self.assertGreater(extreme, 1e-12)

        # Enumerate exact vertices of the recorded rows independently of
        # both the greedy primal and weighted-median dual. One free sign
        # per bin since the two equal radii must sum to zero in error.
        def vertices(case):
            terms = []
            for h in case["history"]:
                r = h["source_radius_J"]
                i, j = [k for k, v in enumerate(r) if v]
                self.assertEqual(r[i], r[j])
                g = h["shoe_out_per_input"]
                terms.append(Fraction(r[i])*(Fraction(g[i])-Fraction(g[j])))
            return [sum(x*y for x, y in zip(signs, terms, strict=True))
                    for signs in product([-1, 1], repeat=2)]

        u, v = map(vertices, result["cases"].values())
        shared = max(y-x for x, y in zip(u, v, strict=True))
        independent = max(v)-min(u)
        audit = pair["shared_support"]
        self.assertEqual(audit["shared_J"], float(shared))
        self.assertEqual(audit["independent_J"], float(independent))
        self.assertEqual(audit["strict_reduction"], strict)
        self.assertAlmostEqual(pair["independent_radius_J"], float(independent), delta=1e-18)
        self.assertAlmostEqual(extreme, float(shared), delta=1e-18)
        if strict:
            self.assertLess(shared, independent)
            self.assertLess(extreme, pair["independent_radius_J"])
        else:
            self.assertEqual(shared, independent)
            self.assertEqual(audit["reduction_J"], 0.)
        for when in ("first", "last"):
            self.assertAlmostEqual(pair[f"exchange_{when}_J"], out, delta=1e-18)
            self.assertAlmostEqual(pair[f"exchange_{when}_radius_J"], extreme, delta=1e-18)
            self.assertAlmostEqual(pair[f"source_{when}_J"], 0., delta=1e-18)

    def test_swap_order_closes(self):
        fixtures.PressureHeating.setUpClass()
        a, b = fixtures.PressureHeating.rows
        c = copy.deepcopy(b)
        c["partner"]["platen_xyz_m"][:, 1] += 1e-6
        paths = {"base": [a, b, a], "offset": [a, c, a]}
        pair, = compare(paths, bins=1, share=0., order=2)["pairs"]
        self.assertLess(pair["closure_J"], 1e-17)
        self.assertLess(pair["source_first_J"], 0.)
        self.assertGreater(pair["exchange_last_J"], pair["exchange_last_radius_J"])
        self.assertGreater(pair["source_first_radius_J"], abs(pair["source_first_J"]))
        self.assertNotEqual(pair["exchange_first_J"], pair["exchange_last_J"])

    def test_reentry_does_not_change_motion(self):
        fixtures.PressureHeating.setUpClass()
        a, b = fixtures.PressureHeating.rows
        paths = {"static": [a, a, a], "moving": [a, b, a]}
        results = {}
        for law in ("reset", "carried"):
            for row in (a, b):
                row["partner"]["resident"]["reentry"] = law
            cases = compare(paths, bins=2, share=.5, order=2, contrast=True)["cases"]
            self.assertEqual(cases["static"]["reset_minus_carried"]["returned_m2"], 0.)
            results[law] = cases["moving"]
        reset, carried = results.values()
        for law, case in results.items():
            d = case["reset_minus_carried"]
            # Two of six points exit and return. Each carried spring must
            # unload an extra cap/kt before sliding in reverse.
            self.assertEqual(d["fixed_path_law"], law)
            self.assertAlmostEqual(d["returned_m2"], 1e-4/3)
            self.assertAlmostEqual(d["work_J"], (2e5)**2/1e12*1e-4/3, delta=1e-17)
            self.assertAlmostEqual(d["work_J"], reset["work_J"]-carried["work_J"], delta=1e-16)
            self.assertAlmostEqual(d["shoe_out_J"], reset["shoe_out_J"]-carried["shoe_out_J"],
                                   delta=1e-18)
            self.assertGreater(d["allocation_radius_J"], 0.)
            self.assertLess(d["allocation_radius_J"], case["allocation_radius_J"])
