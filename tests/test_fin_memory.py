import unittest

import numpy as np

from benchmarks.fin_causal import history, integrals
from benchmarks.fin_memory import C, M, RHO, cover, memory, transfer


class InitialProfile(unittest.TestCase):
    def test_irregular_slope_jumps(self):
        t = np.array([0., .21, .41, .61, 1., 10., 50., 801.63])
        a = np.cos(t)+.3
        d = .0078
        y, m, start = history(t, a, d, 15.)
        alpha = 15/(RHO*C)
        np.testing.assert_allclose(transfer(t, a, d, alpha), (y, m), atol=1e-10)
        np.testing.assert_allclose(memory(t, d, alpha), start)

    def test_finite_rod_mode(self):
        t = np.array([0., .2, .41, 1., 5., 30., 120., 500.])
        d, H, alpha = .0077, .142, 15/(RHO*C)
        # Homogeneous Dirichlet at zero, Neumann at H.
        q = 7.5*np.pi/H
        b = .5*np.sin(q*d)*np.exp(-alpha*(q*q+M*M)*t)
        self.assertTrue(np.all(abs(b) <= .5*memory(t, d, alpha)))
        run = (t, np.zeros_like(t), b)
        other = (t, np.zeros_like(t), -b)
        self.assertAlmostEqual(cover([run, other], cells=2)["min_floor_K"], 0.)
        self.assertGreater(cover([run, other], cells=2, initial_K=0.)["min_floor_K"], .1)

    def test_allowances(self):
        t = np.array([0., .2, .41, 250., 500.])
        a = np.zeros_like(t)
        b = np.array([0., 0., 0., 1., -1.])
        runs = [(t, a, b)]*2
        self.assertGreater(cover(runs, cells=2)["min_floor_K"], .4)
        self.assertEqual(cover(runs, cells=2, far_K=1.)["min_floor_K"], 0.)
        with self.assertRaises(ValueError):
            cover(runs, near_K=-.1)

    def test_lag_memory_against_direct_integration(self):
        from scipy.integrate import quad
        from benchmarks.fin_memory import startup
        d, alpha, tau = .008, 15/(RHO*C), 2.
        gain = np.exp(-M*d)
        for t in (.5, 2., 8., 50., 100.):
            def kernel(x):
                return d*np.exp(-d*d/(4*alpha*x)-alpha*M*M*x)/np.sqrt(4*np.pi*alpha*x**3)
            field = quad(lambda x: memory(x, d, alpha)*np.exp((x-t)/tau)/tau, 0, t)[0]
            near = quad(lambda x: kernel(x)*np.exp((x-t)/tau), 0, t)[0]
            self.assertLess(field+near+np.exp(-t/tau), startup(t, d, alpha, tau, gain))

    def test_timing_budgets(self):
        t = np.rint(np.linspace(0, 200, 1001)*100)/100
        b = np.cos(t)
        runs = [(t, np.zeros_like(t), b)]*2
        options = dict(cells=2, lag_s=2., mismatch_s=.02, curvature=2., skew_s=.01)
        relaxed = cover(runs, **options)
        self.assertAlmostEqual(relaxed["interpolation_K"], .01)
        self.assertLess(relaxed["min_floor_K"], cover(runs, cells=2)["min_floor_K"])
        self.assertLess(max(row["violation_K"] for row in relaxed["rows"]), 2e-9)
        with self.assertRaises(ValueError):
            cover(runs, mismatch_s=.01)

    def test_lipschitz_distance(self):
        from benchmarks.fin_memory import envelope
        t = np.array([0., .1, .8, 1., 4.])
        a = np.array([1., 0., .9, -1., 1.])
        for s in (0., .1, 1., 10.):
            ref = max(abs(x-y)-s*abs(i-j) for i, x in zip(t, a) for j, y in zip(t, a))
            self.assertAlmostEqual(envelope(t, a, s), .5*ref)

    def test_kernel_variation(self):
        from benchmarks.fin_memory import variation, integrals
        t = np.arange(501)/10
        a = .05*t+.03*np.sin(t*5)
        perturbed = a+.02*np.sin(t*10)
        d, alpha = .007, 15/(RHO*C)
        mass = integrals(t, d, alpha)[0]
        slope = np.diff(perturbed)/np.diff(t)
        exact = np.convolve(slope, np.diff(mass))[:len(slope)]
        lines = variation(t, a, alpha, d, np.exp(-M*d), 0., 1.)
        bound = min(b+.02*m for b, m in lines)
        self.assertGreaterEqual(bound, max(abs(exact)))
        self.assertLess(bound, .15)

    def test_joint_scaling(self):
        from benchmarks.fin_memory import loss_remainder
        from scipy.integrate import quad
        alpha = 15/(RHO*C)
        d = .007
        for loss in (.91, .99, 1.08):
            x = (loss-.9)/.2
            def difference(t):
                y = alpha*M*M*t
                base = d*np.exp(-d*d/(4*alpha*t))/np.sqrt(4*np.pi*alpha*t**3)
                return base*((1-x)*np.exp(-.9*y)+x*np.exp(-1.1*y)-np.exp(-loss*y))
            self.assertLess(quad(difference, 0, np.inf)[0], loss_remainder(.9, 1.1))

    def test_joint_interior(self):
        t = np.array([0., .21, 1., 3., 10., 15., 25., 60., 200.])
        a = 8*np.sin(t/12)
        # k=12.5, h=1.07 times nominal for k_ref=15, d=6.3 mm.
        alpha = 12.5/(RHO*C)
        q = 1.07*15/12.5
        b = transfer(t, a, .0063*np.sqrt(q), alpha*q)[0]
        out = cover([(t, a, b)]*2, cells=10, k_range=[12, 18], loss=[.9, 1.1])
        point = 6.3*np.sqrt(15/12.5)
        row, = [r for r in out["rows"] if r["effective_mm"][0] <= point <= r["effective_mm"][1]]
        self.assertAlmostEqual(row["floor_K"], 0.)
        with self.assertRaises(ValueError):
            cover([(t, a, b)]*2, loss=[1., .9])

    def test_dual_bound_and_clock(self):
        from fractions import Fraction as F
        t = np.array([0., .2, .41, 1., 10., 50., 200.])
        a = np.sin(t)
        b = np.cos(t)
        runs = [(t, a, b), (t, a, -b)]
        out = cover(runs, cells=2, loss=(.9, 1.1), dual=True)
        self.assertGreater(out["min_dual_K"], .2)
        for row in out["rows"]:
            dual = row["dual"]
            self.assertLessEqual(F(dual["lower_K"]), F(dual["exact_K"]))
            self.assertAlmostEqual(dual["lower_K"], row["floor_K"], places=8)
            for entry in dual["support"]:
                self.assertLess(F(entry["price"]), 0)
                if "run" in entry:
                    self.assertIn(entry["time_s"], t)

    def test_inexact_multipliers(self):
        from benchmarks.fin_memory import dual_floor
        # One corner. Gain <= 1, |v| <= .5, v+e >= 1, hence e >= .5.
        A = np.array([[1., 0., 0., 0.], [0., 0., -1., -1.]])
        rhs = np.array([1., -1.])
        for weights, expected in (([0., -2.], .5), ([1., -1.], .5), ([-.1, -.5], .15)):
            out = dual_floor(A, rhs, weights, 2, [])
            self.assertAlmostEqual(out["lower_K"], expected)

    def test_disjoint_far_support(self):
        t = np.arange(9.)*100
        a = np.zeros_like(t)
        b = np.array([0., 1., -1., 1., -1., 1., -1., 1., -1.])
        runs = [(t, a, b), (t, a, -b)]
        out = cover(runs, cells=2, far_outliers=2)
        self.assertGreater(out["min_robust_K"], .3)
        for row in out["rows"]:
            seen = set()
            for check in [row["dual"], *row["additional_checks"]]:
                keys = {(x["run"], x["time_s"]) for x in check["support"] if "run" in x}
                self.assertTrue(keys and keys.isdisjoint(seen))
                seen.update(keys)
        with self.assertRaises(ValueError):
            cover(runs, far_outliers=-1)

    def test_one_spike(self):
        t = np.array([0., 100., 200.])
        a = np.zeros_like(t)
        out = cover([(t, a, a), (t, a, np.array([0., 1., 0.]))], cells=2, far_outliers=1)
        self.assertGreater(out["min_dual_K"], .2)
        self.assertEqual(out["min_robust_K"], 0.)

    def test_missing_boundary_knot(self):
        from benchmarks.fin_memory import missing_knot
        t = np.array([0., .2, .41, .61])
        for i in range(len(t)):
            a = np.zeros_like(t)
            a[i] = 2.
            height, area = missing_knot(t, a, 0.)
            self.assertEqual(height, 2.)
            self.assertAlmostEqual(area, t[min(i+1, 3)]-t[max(i-1, 0)])
        a = np.array([0., .2, .41, .61])
        height, area = missing_knot(t, a, 1.)
        self.assertAlmostEqual(height, .4)
        self.assertAlmostEqual(area, .04)

    def test_spike_transferred_to_later_readings(self):
        t = np.arange(101.)/5
        a = np.zeros_like(t)
        a[15] = -80.
        runs = [(t, a, np.zeros_like(t)), (t, -a, np.zeros_like(t))]
        self.assertGreater(cover(runs, cells=24, initial_K=0.)["min_floor_K"], .05)
        relaxed = cover(runs, cells=24, initial_K=0., missing_near=True, lag_s=1., mismatch_s=.02)
        self.assertEqual(relaxed["min_floor_K"], 0.)
        self.assertGreater(relaxed["near_excess"][0]["area_K_s"], 16.)

    def test_drift_against_all_slope_corners(self):
        from itertools import product
        from benchmarks.fin_memory import drift_cost
        terms = [(1, 1, 4), (1, 2, -2), (2, 1, -3), (2, 3, 2)]
        support = [dict(run=r, time_s=t, price=str(-abs(c)), sign=-np.sign(c).item())
                   for r, t, c in terms]
        result = drift_cost(support)
        for separate, linear in product((False, True), repeat=2):
            count = (1+separate)*(1 if linear else 3)
            def reading(z, r, t):
                start = (r-1)*(1 if linear else 3) if separate else 0
                return t*z[start] if linear else sum(z[start:start+t])
            key = ("separate" if separate else "shared")+("_affine" if linear else "_lipschitz")
            self.assertEqual(result[key], max(sum(c*reading(z, r, t) for r, t, c in terms)
                                              for z in product((-1, 1), repeat=count)))

    def test_drift_disjoint_checks(self):
        from benchmarks.fin_memory import drift_floors
        t = np.arange(9.)*100
        a = np.zeros_like(t)
        b = np.array([0., 1., -1., 1., -1., 1., -1., 1., -1.])
        out = cover([(t, a, b), (t, a, -b)], cells=2, far_outliers=2)
        self.assertEqual(set(drift_floors(out["rows"], 0.).values()), {out["min_robust_K"]})
        lower = drift_floors(out["rows"], .001)
        self.assertLessEqual(lower["separate_lipschitz"], lower["shared_affine"])
        with self.assertRaises(ValueError):
            drift_floors(out["rows"], -1.)

    def test_peak_sum_dominates_reflected_images(self):
        from benchmarks.fin_memory import peak_sum
        d, length, alpha = .008, .02, .001
        j = np.arange(10000)
        x = np.r_[2*j*length+d, (2*j+2)*length-d]
        age = x*x/(6*alpha)
        density = x*np.exp(-x*x/(4*alpha*age))/np.sqrt(4*np.pi*alpha*age**3)
        self.assertGreater(peak_sum(alpha, d, d, length), sum(density))
        with self.assertRaises(ValueError):
            peak_sum(alpha, d, length, length)

    def test_continuous_band_needs_no_near_slew(self):
        t = np.array([0., .01, .03, .1, 5., 20., 50., 100.])
        a = np.array([1., -1., 2., 0., 1., 5., 3., 0.])
        runs = [(t, a, np.sin(t))]*2
        opts = dict(cells=3, continuous_near=True, lag_s=1., mismatch_s=.1)
        self.assertEqual(cover(runs, **opts, slew=0.)["min_floor_K"],
                         cover(runs, **opts, slew=10.)["min_floor_K"])
        for extra in (dict(missing_near=True), dict(curvature=1.), dict(slew_only=True)):
            with self.assertRaises(ValueError):
                cover(runs, **opts, **extra)

    def test_unknown_far_times(self):
        t = np.arange(11.)/5
        # Synthetic far observations at different physical times.
        dense = np.arange(201.)/100
        a = np.minimum(t, 1.)*100
        physical = transfer(dense, np.interp(dense, t, a), .0051, 15/(RHO*C))[0]
        b = physical[np.clip(np.arange(11)*20+np.where(np.arange(11)%2, 9, -9), 0, 200)]
        b[0], b[-1] = 1000., -1000.
        runs = [(t, a, b), (t, a, b)]
        out = cover(runs, cells=10, initial_K=0., kernel_skew=True, continuous_near=True,
                    skew_s=.1, dual=True, slew=0.)
        self.assertEqual(out["omitted_far_times_s"], [[0., 2.]]*2)
        self.assertEqual(out["min_dual_K"], 0.)
        self.assertNotIn("far_slew_K_s", out)
        for row in out["rows"]:
            for entry in row["dual"]["support"]:
                if "run" in entry:
                    self.assertIn(entry["time_s"], t[1:-1])
        with self.assertRaises(ValueError):
            cover(runs, skew_s=2., kernel_skew=True, continuous_near=True)
        with self.assertRaises(ValueError):
            cover(runs, kernel_skew=True)

    def test_integrated_slew_tents(self):
        from benchmarks.fin_memory import integrated_slew
        # Flat endpoints saturate the area factor for a constant kernel.
        self.assertEqual(integrated_slew(1., 2., 1., 0.), .5)
        self.assertEqual(integrated_slew(1., 2., 1., 2.), 1.)
        with self.assertRaises(ValueError):
            integrated_slew(-1., 2., 1., 0.)
        # A piecewise constant kernel with one jump inside a sampling interval.
        x = (np.arange(2000)+.5)/2000
        g = np.where(x < .321, 1., .5)
        for m in np.linspace(-1., 1., 41):
            tent = np.minimum(x, m+1-x)-m*x
            self.assertLessEqual(np.mean(g*tent), integrated_slew(1., 1., g.mean(), .25))

    def test_hidden_tents_without_curvature(self):
        t = np.arange(101.)/5
        dense = np.arange(2001.)/100
        tents = np.minimum(np.arange(2001)%20, 20-np.arange(2001)%20)/100
        b = transfer(dense, tents, .006, 15/(RHO*C))[0][::20]
        runs = [(t, np.zeros_like(t), y) for y in (b, -b)]
        opts = dict(cells=8, initial_K=0., slew=1.)
        self.assertGreater(cover(runs, **opts)["min_floor_K"], .005)
        out = cover(runs, **opts, averaged_slew=True, kernel_skew=True)
        self.assertAlmostEqual(out["interpolation_K"], .1)
        self.assertEqual(out["near_slew_K_s"], 1.)
        self.assertEqual(out["min_floor_K"], 0.)
        for extra in (dict(curvature=1.), dict(continuous_near=True)):
            with self.assertRaises(ValueError):
                cover(runs, averaged_slew=True, **extra)

    def test_old_derivative_mass(self):
        from scipy.integrate import quad
        from benchmarks.fin_memory import old_mass
        alpha, d, loss = 4e-6, .007, .06
        gain = np.exp(-d*np.sqrt(loss/alpha))
        ages = np.array([-1., 0., 1., 10., 100., 300.])
        for tau in (0., 2.):
            bound = old_mass(ages, d, alpha, loss, tau, gain)
            self.assertEqual(bound[0], gain)
            self.assertEqual(bound[1], gain)
            self.assertLess(bound[-1], 1e-5)
            for t, upper in zip(ages[2:], bound[2:]):
                def kernel(x):
                    return d*np.exp(-d*d/(4*alpha*x)-loss*x)/np.sqrt(4*np.pi*alpha*x**3)
                actual = quad(kernel, t, np.inf, epsabs=1e-15)[0]
                if tau:
                    actual += quad(lambda x: kernel(x)*np.exp((x-t)/tau), 0, t)[0]
                self.assertLessEqual(actual, upper+1e-12)
        with self.assertRaises(ValueError):
            old_mass(ages, d, alpha, 0., 2., gain)

    def test_recent_history(self):
        t = np.arange(301.)/5
        a = np.minimum(5., .5*t)
        runs = [(t, a, np.sin(t)), (t, a, -np.sin(t))]
        opts = dict(cells=3, averaged_slew=True, kernel_skew=True,
                    skew_s=.01, mismatch_s=.1, lag_s=2., dual=True)
        base = cover(runs, **opts)
        tight = cover(runs, recent=True, **opts)
        self.assertGreater(tight["min_dual_K"], base["min_dual_K"])
        with self.assertRaises(ValueError):
            cover(runs, recent=True)

    def test_spike_kernel_derivative(self):
        from benchmarks.fin_memory import kernel_slope
        alpha, lo, decay = 4e-6, .006, .06
        bound = kernel_slope(alpha, lo, decay)
        t = np.geomspace(.01, 100., 20000)
        for d in (lo, .007, .009):
            for loss in (0., decay):
                g = d*np.exp(-d*d/(4*alpha*t)-loss*t)/np.sqrt(4*np.pi*alpha*t**3)
                self.assertLessEqual(max(abs(np.diff(g)/np.diff(t))), bound)
        with self.assertRaises(ValueError):
            kernel_slope(alpha, 0., decay)

    def test_isolated_excess_with_cuts(self):
        t = np.arange(1001.)/5
        a = np.zeros_like(t)
        opts = dict(cells=3, averaged_slew=True, kernel_skew=True, recent=True,
                    missing_near=True, mismatch_s=.1, lag_s=2., dual=True)
        b = np.sin(t)
        runs = [(t, a, b), (t, a, -b)]
        baseline = cover(runs, **opts)
        tight = cover(runs, spike_area=True, **opts)
        self.assertGreater(tight["min_dual_K"], baseline["min_dual_K"])
        for i in (0, 100, 201, 999, 1000):
            bad = a.copy()
            bad[i] = 5.
            out = cover([(t, bad, a), (t, -bad, a)], spike_area=True, **opts)
            self.assertEqual(out["min_floor_K"], 0.)
        with self.assertRaises(ValueError):
            cover(runs, spike_area=True)

    def test_centred_signed_tents(self):
        from benchmarks.fin_memory import centred_slew
        # A unit kernel on the middle half and zero elsewhere reaches
        # the local oscillation bound. Total variation counts two jumps.
        self.assertEqual(centred_slew([1.], 1., .5, 1.), .25)
        for m in np.linspace(-1., 1., 21):
            x = (np.arange(1000)+.5)/1000
            tent = np.minimum((1-m)*x, (1+m)*(1-x))
            for left in (.1, .25, .35):
                self.assertLessEqual(np.mean(tent*((x > left) & (x < left+.5))), .1875+1e-12)
        with self.assertRaises(ValueError):
            centred_slew([0.], 1., 1., 1.)

    def test_nonuniform_tent_threshold(self):
        from benchmarks.fin_memory import centred_slew, integrated_slew
        w = np.array([.2, .21, .05, .2, .4, .3])
        for gain in (.03, .1, .2, .31, 1.):
            best = min(h*gain+.2*sum(w*np.maximum(w-h, 0.)) for h in [0., *w])
            self.assertAlmostEqual(centred_slew(w, 1., gain, .2),
                                   min(integrated_slew(.4, 1., gain, .2), best/4+.004))
        t = np.arange(501.)/5
        runs = [(t, np.zeros_like(t), y) for y in (np.sin(t), -np.sin(t))]
        opts = dict(cells=2, averaged_slew=True)
        self.assertGreater(cover(runs, centred=True, **opts)["min_floor_K"],
                           cover(runs, **opts)["min_floor_K"])
        with self.assertRaises(ValueError):
            cover(runs, centred=True)

    def test_ambient_transfer_against_finite_rod(self):
        from benchmarks.fin_memory import ambient_time
        alpha, length, distance = 4e-6, .142, .007
        bound = ambient_time(distance, alpha, .045, 2., .1, .055)
        for gamma in (.045, .05, .055):
            s = 1j*np.r_[0., np.geomspace(1e-5, 10., 50)]
            q = np.sqrt((s+gamma)/alpha)
            g = np.cosh((length-distance)*q)/np.cosh(length*q)
            for a, b in ((0., 0.), (1.9, 2.), (2., 1.9), (.1, 0.)):
                # Solve transformed distributed forcing + imposed boundary
                # with zero near indicated excess and unit ambient derivative.
                direct = (a*g+(g-1)/(s+gamma)-b)/(1+b*s)
                self.assertLessEqual(max(abs(direct)), bound)
        with self.assertRaises(ValueError):
            ambient_time(distance, alpha, .045, 1., 2.)

    def test_ambient_relaxation(self):
        t = np.arange(501.)/5
        runs = [(t, np.zeros_like(t), y) for y in (np.sin(t), -np.sin(t))]
        cold = cover(runs, cells=2)
        varied = cover(runs, cells=2, ambient_K_s=.01)
        self.assertLess(varied["min_floor_K"], cold["min_floor_K"])
        self.assertEqual(varied["ambient_K_s"], .01)
        with self.assertRaises(ValueError):
            cover(runs, ambient_K_s=-.01)

    def test_rectangular_mean_shift(self):
        from benchmarks.fin_memory import mean_shift
        for skew in (0., .01, .03):
            for width in (0., .01, .02, .04, .1):
                actual = np.mean(abs(skew+width*((np.arange(10000)+.5)/10000-.5)))
                self.assertAlmostEqual(actual, mean_shift(skew, width))
        with self.assertRaises(ValueError):
            mean_shift(0., -.1)

    def test_rectangular_support_and_slew(self):
        t = np.arange(101.)/5
        runs = [(t, np.zeros_like(t), y) for y in (np.sin(t), -np.sin(t))]
        opts = dict(cells=2, kernel_skew=True, averaged_slew=True, skew_s=.01)
        base = cover(runs, **opts)
        widened = cover(runs, near_width_s=.04, far_width_s=.4, **opts)
        self.assertEqual(widened["near_band_K"], .01)
        self.assertAlmostEqual(widened["mean_shift_s"], .10025)
        self.assertEqual(widened["omitted_far_times_s"], [[0., .2, 19.8, 20.]]*2)
        self.assertLess(widened["min_floor_K"], base["min_floor_K"])
        with self.assertRaises(ValueError):
            cover(runs, far_width_s=.1)

    def test_paired_window_difference(self):
        t = np.arange(101.)/5
        runs = [(t, np.zeros_like(t), y) for y in (np.sin(t), -np.sin(t))]
        opts = dict(cells=2, kernel_skew=True, averaged_slew=True, skew_s=.01, lag_s=.2,
                    mismatch_s=.1, recent=True, missing_near=True, spike_area=True, dual=True)
        for width in (.02, .04, .06):
            result = cover(runs, paired_widths=True, near_width_s=width, far_width_s=.04, **opts)
            point = cover(runs, near_K=abs(width-.04)/4, **opts)
            self.assertEqual(result["rows"], point["rows"])
            self.assertEqual(result["reach_s"], .01)
            self.assertTrue(result["initial_bounds_on_window_means"])
        with self.assertRaises(ValueError):
            cover(runs, paired_widths=True, far_width_s=-1., **opts)

    def test_paired_coupling_is_sharp(self):
        # A unit-speed absolute-value history reaches equality at its kink.
        u = (np.arange(2000)+.5)/2000-.5
        for width in (0., .05, .2):
            delta = np.mean(abs(width*u)-abs(.1*u))
            self.assertAlmostEqual(delta, (width-.1)/4)

    def test_derivative_tents_with_sign_change(self):
        from benchmarks.fin_memory import kernel_slope, centred_slew, integrals
        alpha, d = 4e-6, .006
        peak = 6**1.5*np.exp(-1.5)/np.sqrt(4*np.pi)*alpha/d**2
        decay = alpha*M*M
        slope = kernel_slope(alpha, d, decay)
        # Integrate the actual tent derivatives using independent step masses.
        knots = np.arange(101.)/5
        bound = centred_slew(np.diff(knots), 1., 2*peak, 2*slope)
        for fraction in (.2, .5, .8):
            interior = knots[:-1]+.2*fraction
            for clock in (1.98, 5.51, 20.):
                def at(t):
                    return integrals(np.maximum(clock-t, 0.), d, alpha)[0]
                first = at(knots[:-1])-at(interior)
                last = at(interior)-at(knots[1:])
                # Choose the worst sign independently on each interval.
                actual = sum(abs(2*(1-fraction)*first-2*fraction*last))
                # The largest absolute departure may use a chord of either sign.
                self.assertLessEqual(actual, bound)

    def test_lag_area_reduces_charge(self):
        t = np.arange(501.)/5
        runs = [(t, np.zeros_like(t), y) for y in (np.sin(t), -np.sin(t))]
        options = dict(cells=2, kernel_skew=True, averaged_slew=True, centred=True,
                       recent=True, lag_s=.2, mismatch_s=.1, dual=True)
        baseline = cover(runs, **options)
        tightened = cover(runs, lag_area=True, **options)
        self.assertGreater(tightened["min_dual_K"], baseline["min_dual_K"])
        with self.assertRaises(ValueError):
            cover(runs, lag_area=True)

    def test_common_reference_ramp(self):
        from benchmarks.fin_memory import reference_time
        # For equal sensor lags the error is the ramp minus its boundary
        # response. A reflecting tip increases that response.
        t = np.r_[0., np.geomspace(.001, 900., 100)]
        alpha = 15/(RHO*C)
        for d in (.005, .009):
            mass, moment = integrals(t, d, alpha)
            err = t*(1-mass)+moment
            cost = reference_time(t, d, alpha, alpha*M*M, alpha*M*M, 0.)
            self.assertTrue(np.all(err <= cost+1e-12))
            self.assertLess(cost[-1], .8*t[-1])
        with self.assertRaises(ValueError):
            reference_time(-1., d, alpha, .05, .06, 0.)

    def test_varying_reference(self):
        t = np.arange(501.)/5
        runs = [(t, np.zeros_like(t), y) for y in (np.sin(t), -np.sin(t))]
        fixed = cover(runs, cells=2)
        moved = cover(runs, cells=2, reference_K_s=.001)
        self.assertLess(moved["min_floor_K"], fixed["min_floor_K"])
        self.assertEqual(moved["reference_K_s"], .001)
        with self.assertRaises(ValueError):
            cover(runs, reference_K_s=float("nan"))

    def test_triangular_quantiles(self):
        from benchmarks.fin_memory import paired_shift, triangular_shift
        u = (np.arange(100000)+.5)/100000
        box = .5*u
        triangle = .5*(1-np.sqrt(1-u))
        for width in (0., .05, .1, .145, .2, .25):
            for skew in (0., .02, .05, .2):
                expected = np.mean(np.maximum(width*triangle, skew))
                self.assertAlmostEqual(triangular_shift(skew, width), expected, places=8)
            for a, b in ((False, False), (False, True), (True, False), (True, True)):
                expected = np.mean(abs(width*(triangle if a else box)-.1*(triangle if b else box)))
                self.assertAlmostEqual(paired_shift(width, .1, a, b), expected, places=8)
        with self.assertRaises(ValueError):
            triangular_shift(-.01, 1.)
        with self.assertRaises(ValueError):
            paired_shift(1., np.inf, True, True)

    def test_equal_width_different_shape(self):
        t = np.arange(51.)/5
        runs = [(t, t, t)]*2
        opts = dict(cells=1, kernel_skew=True, averaged_slew=True, near_width_s=.12,
                    far_width_s=.12, paired_widths=True, far_triangle=True)
        self.assertAlmostEqual(cover(runs, **opts)["near_band_K"], .01)
        self.assertEqual(cover(runs, near_triangle=True, **opts)["near_band_K"], 0.)
