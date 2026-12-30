import unittest

import numpy as np

from benchmarks.shoe_partner_depth import study as depth
from benchmarks.shoe_partner_face import chart, hat, study
from benchmarks.shoe_partner_square import motion


class Face(unittest.TestCase):
    def test_hat_restriction(self):
        rows = motion(.002, "reset")
        for n in (1, 2, 3, 5):
            fine, P = chart(rows, n)
            yz = fine[0]["yz_m"]
            for point in ([0., 0.], [.01, .01], [.001, .003], [.007, .002], [.004, .004]):
                value = hat(point, n)
                self.assertGreaterEqual(value.min(), 0.)
                np.testing.assert_allclose(value @ yz, point, atol=1e-16)
                np.testing.assert_allclose(value @ P[:-4, :-4], hat(point, 1), atol=1e-15)

    def test_one_plane(self):
        paths = {"run": motion(.002, "reset")}
        case = study(paths, plane=1, bins=1, consistent=True)["cases"]["run"]
        other = depth(paths, [(2, 2)], capacities=True, bins=1)["cases"]["run"]["depths"][0]
        self.assertAlmostEqual(case["coarse_J"], other["capacity_changes"]["both"]["shoe_out_J"],
                               delta=1e-15)
        self.assertAlmostEqual(case["change_J"], 0., delta=1e-16)
        self.assertLess(case["shared_radius_J"], 1e-18)

    def test_nonnested_motion(self):
        a, b, _ = motion(.002, "reset")
        paths = {"rest": [a, a, a], "motion": [a, b, a]}
        out = study(paths, plane=3, bins=1)
        case = out["cases"]["motion"]
        self.assertLess(case["restriction_W_K"], 1e-13)
        self.assertLess(case["restriction_J"], 1e-16)
        self.assertGreater(abs(case["change_J"]), case["shared_radius_J"])
        pair, = out["pairs"]
        self.assertAlmostEqual(pair["change"]["value_J"], case["change_J"])
        self.assertLess(pair["change"]["radius_J"], pair["coarse"]["radius_J"])
        with self.assertRaises(ValueError):
            study(paths, plane=0)

    def test_plate_hats_across_internal_edges(self):
        from benchmarks.shoe_partner_face import remap

        rows = motion(.002, "reset")
        yz = np.array(rows[0]["yz_m"])
        fine, P = chart(rows, 5)
        for ids in rows[0]["local_faces"]:
            a, b = np.array([.5, .4, .1]), np.array([.05, .35, .6])
            piece = dict(nodes=ids, centre=.5*(a+b), radius=.5*abs(a-b))
            centre, radius = remap(yz, piece, 5, fine[0]["yz_m"])
            np.testing.assert_allclose((centre @ P[:-4, :-4])[ids], piece["centre"])
            for shape in np.linspace(a, b, 81):
                v = hat(shape @ yz[ids], 5)
                self.assertTrue((abs(centre-v) <= radius+1e-14).all())

    def test_different_surface_counts(self):
        paths = {"run": motion(.002, "reset")}
        for m in (1, 2):
            case = study(paths, bins=1, plane=m, plate_plane=3)["cases"]["run"]
            self.assertLess(case["restriction_J"], 1e-15)
            self.assertLess(case["restriction_W_K"], 1e-14)
            self.assertGreater(case["shared_radius_J"], 0.)

    def test_overlay_extrema(self):
        from benchmarks.shoe_partner_face import piece_range

        # Wide box covers one triangle. The fine nodal maximum is at
        # an interior vertex. Its reflected neighbour must not enter.
        g = np.zeros((2, 1, 25))
        g[0, 0, 7] = 3.
        g[0, 0, 11] = 5.
        g[1] = -g[0]
        for nodes, peak in (([0, 1, 3], 3.), ([0, 3, 2], 5.)):
            rec = dict(nodes=nodes, centre=[1/3]*3, radius=[1.]*3)
            bounds = piece_range([(0, .5, rec)], 4, g)
            np.testing.assert_allclose(bounds, [[0., peak/2], [-peak/2, 0.]])
            # Shrink to a single point on the diagonal.
            rec.update(centre=[.5, 0., .5] if nodes[1] == 1 else [.5, .5, 0.], radius=[0.]*3)
            np.testing.assert_allclose(piece_range([(0, .5, rec)], 4, g), 0.)

    def test_material_interval(self):
        a, b, _ = motion(.002, "reset")
        paths = {"still": [a]*3, "move": [a, b, a]}
        for m in (1, 3):
            r = study(paths, bins=1, plane=2, plate_plane=m, piece_bounds=True)
            pair, = r["pairs"]
            for key in ("change", "refined"):
                value = pair[key]["value_J"]
                radius = pair[key]["radius_J"]
                lo, hi = pair["piece_"+key+"_J"]
                self.assertLessEqual(value-radius-1e-16, lo)
                self.assertLessEqual(lo, value+1e-16)
                self.assertLessEqual(value, hi+1e-16)
                self.assertLessEqual(hi, value+radius+1e-16)

    def test_integrated_constant_slip(self):
        from benchmarks.shoe_partner_face import piece_range
        from benchmarks.shoe_partner_square import CAP, YIELD
        from os_physics.contact_trace import trace

        # During the outward stroke, a single point sees uniform slip
        # from yield to the stop. Integrate each fine hat exactly by
        # splitting at its y and y-z breaks.
        d, n = .002, 4
        rows = motion(d, "reset")
        y, z = .003, .006
        x = [r["partner"]["platen_xyz_m"] for r in rows[:2]]
        cuts = {YIELD, d}
        for j in range(-n, n+1):
            for q in (y, y-z):
                u = q-.01*j/n
                if YIELD < u < d:
                    cuts.add(u)
        cuts = sorted(cuts)
        exact = sum(CAP*(b-a)*hat([y-.5*(a+b), z], n) for a, b in zip(cuts, cuts[1:]))
        last = np.inf
        for bins in (1, 8, 32):
            r = trace(rows[0]["yz_m"], rows[0]["local_faces"], x, [[1e-6, y, z]]*2,
                      [y, z], 1e12, 1e12, .2, reentry="reset", projected=True,
                      allocation_pieces=True, last_bins=bins)
            pieces = [(0, p["work_J_m2"], p) for p in r["allocation_pieces"]]
            lo, hi = piece_range(pieces, n, np.eye((n+1)**2)[:, None, :]).T
            self.assertTrue(np.all((lo-1e-10 <= exact) & (exact <= hi+1e-10)))
            self.assertLess(max(hi-lo), last)
            last = max(hi-lo)

    def test_interaction_restriction(self):
        a, b, _ = motion(.002, "reset")
        paths = {"still": [a]*3, "move": [a, b, a]}
        def pair(n, m, mixed=False):
            return study(paths, bins=1, plane=n, plate_plane=m, mixed=mixed,
                         piece_bounds=True, consistent=True)["pairs"][0]
        left = pair(2, 1)
        right = pair(1, 3)
        both = pair(2, 3, True)
        effects = both["effects"]
        for name, direct in (("shoe", left), ("plate", right)):
            self.assertAlmostEqual(effects[name]["value_J"], direct["change"]["value_J"],
                                   delta=1e-15)
            interaction = effects[name+"_after_"+("shoe" if name == "plate" else "plate")]
            self.assertAlmostEqual(interaction["value_J"]-effects[name]["value_J"],
                                   effects["interaction"]["value_J"], delta=1e-15)
        change = sum(effects[key]["value_J"] for key in ("shoe", "plate", "interaction"))
        self.assertAlmostEqual(change, both["change"]["value_J"], delta=1e-15)
        control = pair(1, 2, True)["effects"]["interaction"]
        self.assertLess(max(abs(x) for x in control["piece_J"]), 1e-15)
