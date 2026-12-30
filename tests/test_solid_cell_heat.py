import unittest

import numpy as np

from os_physics import mesh, solve, thermal_overlap


class SolidCellHeat(unittest.TestCase):
    def setUp(self):
        box = dict(size_m=[.02, .01, .01], frame="bench")
        self.source = mesh.solve([2, 1, 1], **box, axis_fractions={"x": [0., .2, 1.]})
        target = self.target = mesh.solve([1, 1, 1], **box)
        self.case = {k: target[k] for k in ("nodes_m", "tetrahedra", "frame")}
        self.case.update(kind="solid", fixed=[3*i+j for i in target["node_sets"]["x-"] for j in range(3)],
                         material_ids=[0]*6, materials=[dict(E_Pa=70e9, nu=.25, alpha_per_K=1e-5)])

    def test_affine(self):
        field = lambda g: np.array(g["nodes_m"]) @ [300., 500., -120.]
        r = thermal_overlap.solve(self.source, self.target, field(self.source), 1e6)
        direct = solve(dict(self.case, cell_mean_K=r["cell_mean_K"]))
        old = solve(dict(self.case, delta_K=field(self.target).tolist()))
        self.assertEqual(direct["stress_location"], "cell_average")
        for key, tol in (("displacement_m", 1e-18), ("reaction_N", 1e-11), ("stress_Pa", 1e-6)):
            np.testing.assert_allclose(direct[key], old[key], atol=tol, rtol=0.)

    def test_constrained_temperature_kink(self):
        # The volume mean of max(x/L - .2, 0) is .32, its value at
        # the centroid of a tetrahedron need not equal the cell mean.
        T = np.maximum(np.array(self.source["nodes_m"])[:, 0]/.02-.2, 0.)
        r = thermal_overlap.solve(self.source, self.target, T, 1e6)
        result = solve(dict(self.case, cell_mean_K=r["cell_mean_K"], fixed=list(range(24))))
        stress = np.array(result["stress_Pa"])
        np.testing.assert_allclose(stress[:, :3].mean(axis=0), -70e9*1e-5*.32/.5)
        np.testing.assert_allclose(stress[:, 3:], 0.)
        self.assertGreater(np.ptp(stress[:, 0]), 1e5)

    def test_incompatible_inputs(self):
        case = dict(self.case, cell_mean_K=[1.]*6)
        for options in (dict(delta_K=[0.]*8), dict(order=2), dict(cell_mean_K=[0.]*5),
                        dict(cell_mean_K=[np.inf]*6), dict(energy_audit=True),
                        dict(traction_jump_count=1), dict(strain_gauges=[]), dict(force_sections=[]),
                        dict(materials=[dict(case["materials"][0],
                                             alpha_law=dict(slope_per_K2=1e-8, range_delta_K=[0., 10.]))])):
            with self.assertRaises(ValueError):
                solve(dict(case, **options))

    def test_cell_energy_and_virtual_work(self):
        field = lambda g: np.array(g["nodes_m"]) @ [300., 500., -120.]
        r = thermal_overlap.solve(self.source, self.target, field(self.source), 1e6)
        case = dict(self.case, energy_audit=True)
        old = solve(dict(case, delta_K=field(self.target).tolist()))
        direct = solve(dict(case, cell_mean_K=r["cell_mean_K"], cell_variance_K2=r["cell_variance_K2"]))
        e = direct["elastic_energy"]
        np.testing.assert_allclose(e["cell_J"], old["elastic_energy"]["cell_J"], atol=1e-16, rtol=0.)
        self.assertLess(abs(e["virtual_work_J"]["imbalance"]), 1e-16)
        for variance in ([-1.]*6, [np.inf]*6, [0.]*5):
            with self.assertRaises(ValueError):
                solve(dict(case, cell_mean_K=r["cell_mean_K"], cell_variance_K2=variance))
        with self.assertRaises(ValueError):
            solve(dict(case, cell_variance_K2=r["cell_variance_K2"]))

    def test_constrained_kink_energy(self):
        t = np.maximum(np.array(self.source["nodes_m"])[:, 0]/.02-.2, 0.)
        r = thermal_overlap.solve(self.source, self.target, t, 1e6)
        case = dict(self.case, fixed=list(range(24)), energy_audit=True, cell_mean_K=r["cell_mean_K"])
        energy = solve(dict(case, cell_variance_K2=r["cell_variance_K2"]))["elastic_energy"]
        lower = solve(dict(case, cell_variance_K2=[0.]*6))["elastic_energy"]
        expected = .5*2e-6*3*70e9/.5*1e-10*.8**3/3
        self.assertAlmostEqual(energy["solid_J"], expected, delta=1e-18)
        self.assertLess(lower["solid_J"], expected)

    def test_equal_cell_moments_do_not_fix_surface_stress(self):
        # Four source layers straddle the neutral plane. Their odd
        # perturbation is orthogonal to 1, z and z², hence also to
        # each target tetrahedron's quadratic cross-section area.
        box = dict(size_m=[.02, .01, .002], origin_m=[0., 0., -.001], frame="beam")
        a = mesh.solve([1, 1, 4], **box)
        b = mesh.solve([1, 1, 1], **box)
        phi = np.repeat([-1., 5/6, 0., -5/6, 1.], 4)
        fields = [thermal_overlap.solve(a, b, 10+s*5*phi, 1e6) for s in (1, -1)]
        for r in fields:
            np.testing.assert_allclose(r["cell_mean_K"], 10., atol=1e-13, rtol=0.)
            self.assertAlmostEqual(np.mean(r["cell_variance_K2"]), 25*7/27)
        np.testing.assert_allclose(fields[0]["cell_variance_K2"], fields[1]["cell_variance_K2"],
                                   atol=1e-13, rtol=0.)
        # Independent free beam reference, not a 3D end constraint.
        q, w = np.polynomial.legendre.leggauss(2)
        u = (np.arange(4)[:, None]+.5)*.5-1+q*.25
        f = np.interp(u, np.linspace(-1., 1., 5), phi[::4])
        mean = lambda values: float((values @ w).sum()/8)
        z = u*.001
        for s in (1, -1):
            T = 10+s*5*f
            kappa = 1e-5*mean(z*T)/mean(z*z)
            self.assertAlmostEqual(kappa, 0., delta=1e-15)
            stress = 70e9*(1e-5*(mean(T)-T)+kappa*z)
            self.assertAlmostEqual(mean(stress**2)/(2*70e9), 22.685185185185187)
            top = 70e9*(1e-5*(mean(T)-(10+s*5))+kappa*.001)
            self.assertAlmostEqual(top, -s*3.5e6)
        linear = 10+5*np.sqrt(7)/3*u
        self.assertAlmostEqual(mean((linear-mean(linear))**2), 25*7/27)
        self.assertAlmostEqual(1e-5*mean(z*linear)/mean(z*z), .04409585518440985)

    def test_quadratic_affine_comparison(self):
        field = lambda g: np.array(g["nodes_m"]) @ [300., 500., -120.]
        r = thermal_overlap.solve(self.source, self.target, field(self.source), 1e6)
        case = dict(self.case, energy_audit=True, order=2)
        old = solve(dict(case, delta_K=field(self.target).tolist()))
        direct = solve(dict(case, cell_mean_K=r["cell_mean_K"], cell_variance_K2=r["cell_variance_K2"],
                            cell_covariance_K=r["cell_covariance_K"]))
        for key, tolerance in (("displacement_m", 1e-18), ("mid_displacement_m", 1e-18),
                               ("reaction_N", 1e-10), ("mid_reaction_N", 1e-10), ("stress_Pa", 1e-6)):
            np.testing.assert_allclose(direct[key], old[key], atol=tolerance, rtol=0.)
        np.testing.assert_allclose(direct["elastic_energy"]["cell_J"], old["elastic_energy"]["cell_J"],
                                   atol=1e-16, rtol=0.)
        self.assertLess(abs(direct["elastic_energy"]["virtual_work_J"]["imbalance"]), 1e-16)

    def test_quadratic_work_with_kink(self):
        # Prescribe u_x=x²/(2L) in the virtual field. Its axial strain
        # x/L needs the first thermal moment, not just the mean.
        L = .02
        t = np.maximum(np.array(self.source["nodes_m"])[:, 0]/L-.2, 0.)
        r = thermal_overlap.solve(self.source, self.target, t, 1e6)
        case = dict(self.case, order=2, energy_audit=True, fixed=list(range(24)),
                    cell_mean_K=r["cell_mean_K"], cell_variance_K2=r["cell_variance_K2"],
                    cell_covariance_K=r["cell_covariance_K"])
        direct = solve(case)
        x = np.array(self.target["nodes_m"])[:, 0]
        mid = x[direct["mid_edges"]].mean(axis=1)
        work = -(x*x @ np.array(direct["reaction_N"])[:, 0]
                 +mid*mid @ np.array(direct["mid_reaction_N"])[:, 0])/(2*L)
        expected = 2e-6*70e9*1e-5/.5*(.8**3/3+.2*.8**2/2)
        self.assertAlmostEqual(work, expected, delta=1e-14)
        self.assertAlmostEqual(direct["elastic_energy"]["solid_J"], 7.168e-6, delta=1e-18)
        self.assertGreater(min(direct["unresolved_variance_K2"]), 0.)
        for updates in (dict(order=1), dict(cell_mean_K=None), dict(cell_variance_K2=[0.]*6),
                        dict(cell_covariance_K=[[1.]*4]*6), dict(cell_covariance_K=[[1., -1.]]*6)):
            with self.assertRaises(ValueError):
                solve(dict(case, **updates))
