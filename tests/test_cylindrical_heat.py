import unittest

import numpy as np

from os_physics import quadratic_heat as heat


def sector(ring=False):
    counts, width, offset = ((4, 7), 2*np.pi, .21) if ring else ((1, 3), 1., 0.)
    # R=2 m, one radian by one metre. Two faces against six.
    nodes, cells, patches = [], [], []
    for count, apex in zip(counts, (0., 3.)):
        start = len(nodes)
        for theta in np.linspace(-width/2, width/2, count+1)+(offset if apex else 0.):
            nodes.extend([[2*np.cos(theta), 2*np.sin(theta), z] for z in (0., 1.)])
        tip = len(nodes)
        faces = []
        for j in range(start, tip-2, 2):
            if not ring:
                if j == start:
                    nodes.append([apex, 0., .5])
            else:
                angle = np.arctan2(*np.add(nodes[j], nodes[j+2])[1::-1])
                nodes.append([apex*np.cos(angle), apex*np.sin(angle), .5])
            for face in ([j, j+2, j+3], [j, j+3, j+1]):
                if apex:
                    face.reverse()
                faces.append(face)
                cells.append([len(nodes)-1, *face])
        patches.append(faces)
    xyz = np.array(nodes)
    pressure = dict(signed_Pa=(2*xyz[:, 2]-1).tolist(), slope_W_m2K_Pa=4., background_W_m2K=1.)
    return dict(nodes_m=xyz, tetrahedra=cells, material_ids=[0]*len(cells),
                conductivity_W_mK=[2.], reference_K=300.,
                contacts=[dict(nonmatching=True, faces=patches[0], other=patches[1],
                               h_W_m2K=pressure, cylinder=dict(origin_m=[0., 0., 0.],
                               axis=[0., 0., 1.], radial=[1., 0., 0.], radius_m=2.))])


class Cylinder(unittest.TestCase):
    def test_weighted_jump(self):
        model = sector()
        def matrix(contacts):
            return heat._operators(**dict(model, contacts=contacts), fluxes=[], baths=[],
                                   generation_W_m3=0., capacity_J_m3K=None)
        K, _, _, links, _, edges, *_ = matrix(model["contacts"])
        C = K - matrix([])[0]
        indices, audit, flow = links[0]
        self.assertAlmostEqual(audit["area_m2"], 2.)
        self.assertAlmostEqual(audit["pressed_m2"], 1.)
        self.assertAlmostEqual(audit["pressure_integral_N"], .5)
        self.assertAlmostEqual(audit["conductance_W_K"], 4.)
        # Prescribe z² on A only. Check P2 flow and energy against the
        # integrals of h z² and h z⁴, h=1+4 max(2z-1,0).
        z = model["nodes_m"][:, 2]
        jump = np.r_[z, z[np.asarray(edges)].mean(axis=1)]**2
        jump[np.r_[np.arange(len(z)), np.asarray(edges)[:, 0]] >= 5] = 0.
        def integral(k):
            return 2*(1/(k+1)+8*(1-.5**(k+2))/(k+2)-4*(1-.5**(k+1))/(k+1))
        self.assertAlmostEqual(jump @ C @ jump, integral(4), places=12)
        self.assertAlmostEqual((flow*jump[indices]).sum(), integral(2), places=12)
        np.testing.assert_allclose(C @ np.ones(len(jump)), 0., atol=1e-13)

    def test_thermal_cycle(self):
        model = sector()
        contact = model["contacts"][0]
        off = dict(contact, h_W_m2K=dict(signed_Pa=[-1.]*len(model["nodes_m"]), slope_W_m2K_Pa=4.))
        result = heat.solve(**model, times_s=[0., 1., 2.], initial_K=300., capacity_J_m3K=[5.],
                            generation_W_m3=[3.]*2+[0.]*6, loads=[dict(contacts=[off]), {}])
        cold, hot = result["history"]
        self.assertEqual(cold["contact_W"], [0.])
        self.assertGreater(hot["contact_W"][0], 0.)
        for row in (cold, hot):
            self.assertAlmostEqual(row["storage_W"], row["input_W"])
        cells = model["nodes_m"][model["tetrahedra"]][2:]
        volumes = np.linalg.det(cells[:, 1:]-cells[:, :1])/6
        self.assertAlmostEqual(5*volumes @ result["moments"]["cell_mean_K"][2:], hot["contact_W"][0])

    def test_full_ring(self):
        model = sector(ring=True)
        model.update(initial_K=300., capacity_J_m3K=[5.], times_s=[0., 1.],
                     generation_W_m3=[3.]*8+[0.]*14)
        def solve(angle):
            model["contacts"][0]["cylinder"]["radial"] = [np.cos(angle), np.sin(angle), 0.]
            row = heat.solve(**model)["history"][0]
            coverage = row["contact_coverage"]["0"]
            for key, value in (("area_m2", 4*np.pi), ("pressed_m2", 2*np.pi),
                               ("pressure_integral_N", np.pi), ("conductance_W_K", 8*np.pi)):
                self.assertAlmostEqual(coverage[key], value)
            for side in ("a", "b"):
                np.testing.assert_allclose(coverage["covered_fraction_"+side], 1.)
            return row["contact_W"][0]
        self.assertAlmostEqual(solve(0.), solve(.77), places=11)

    def test_bad_chart(self):
        model = sector()
        spec = model["contacts"][0]
        spec["cylinder"]["radial"] = [-1., 0., 0.]
        row = heat.solve(**model, initial_K=300., times_s=[0., 1.],
                         capacity_J_m3K=[5.])["history"][0]
        self.assertAlmostEqual(row["contact_coverage"]["0"]["area_m2"], 2.)
        spec["cylinder"]["radius_m"] = 2.01
        with self.assertRaisesRegex(ValueError, "tolerance"):
            heat.solve(**model)
