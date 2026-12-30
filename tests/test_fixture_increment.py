from fractions import Fraction as F
import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.fixture_increment import contact_return, propagate


def exact(start):
    """Scalar unit oscillator, gap one, unilateral stiffness four, unit steps."""
    u, v, a = F(start), F(0), F(0)
    result = [(u, v)]
    for _ in range(2):
        # Solve endpoint displacement directly. k contributes k*(u-1).
        trial = u+v+a/4
        free = trial*4/5
        u = free if free <= 1 else (trial+1)*4/9
        next_a = -u-4*max(0, u-1)
        v += (a+next_a)/2
        a = next_a
        result.append((u, v))
    return result


class Increment(unittest.TestCase):
    def test_entry_and_exit_in_both_orders(self):
        one, zero = csr_matrix([[1.]]), csr_matrix([[0.]])
        for start, other in ((1, 2), (2, 1)):
            a, b = exact(start), exact(other)
            self.assertLess(a[-1][0], 1)
            self.assertLess(b[-1][0], 1)
            frames, other_frames = [], []
            for (x, _), (y, _) in zip(a[1:], b[1:]):
                old, new = (4*one if i > 1 else zero for i in (x, y))
                force = contact_return(one, np.array([float(x-1)]), old, new)
                frames.append((one+new, zero, force))
                other_force = contact_return(one, np.array([float(y-1)]), old, new)
                other_frames.append((one+old, zero, other_force))
            out = propagate(one, frames, [other-start], np.ones(1), 1., (0., 2.))
            for r, (x, v), (y, w) in zip(out["traces"]["combined"], a, b, strict=True):
                self.assertAlmostEqual(r["tilt_nrad"], float(y-x), places=13)
                self.assertAlmostEqual(r["tilt_rate_nrad_s"], float(w-v), places=13)
            means = {k: v["mean_nrad"] for k, v in out["windows"].items()}
            self.assertAlmostEqual(means["combined"], means["initial"]+means["contact"])
            self.assertNotEqual(means["contact"], 0.)
            alt = propagate(one, other_frames, [other-start], np.ones(1), 1., (0., 2.))
            self.assertAlmostEqual(means["combined"], alt["windows"]["combined"]["mean_nrad"])
            self.assertNotAlmostEqual(means["contact"], alt["windows"]["contact"]["mean_nrad"])

    def test_empty_run(self):
        with self.assertRaises(ValueError):
            propagate(None, [], [], [], 1., (0., 1.))

    def test_lost_endpoint_after_common_load(self):
        # Unit mass and stiffness, constant force one, h=2. The exact
        # first displacement is (start+1)/2 with zero starting acceleration.
        one, zero = csr_matrix([[1.]]), csr_matrix([[0.]])
        tiny = 2.**-52
        self.assertEqual(((1.+tiny)+1.)/2-1., 0.)
        out = propagate(one, [(one, zero, np.zeros(1))], [tiny], np.ones(1), 2., (0., 2.))
        self.assertEqual(out["traces"]["combined"][1]["tilt_nrad"], tiny/2)

    def test_stored_defects(self):
        from benchmarks.fixture_increment import audit

        unit = csr_matrix([[1.]])
        frames = [(5*unit, 3*unit, np.array([3.]))]
        base = np.array([[[100.], [0.], [0.]], [[101.], [2.], [1.]]])
        trial = base+np.array([[[1.], [0.], [0.]], [[5.], [7.], [2.]]])
        result = audit(2*unit, frames, base, trial, np.ones(1), 2., (0., 2.), 4., 0.)
        self.assertEqual(result["records"], [dict(time_s=2., balance_N=47.,
                                                 displacement_m=2., velocity_m_s=5.)])
        # One full segment anchored at u0 integrates to u0 + v1/3.
        # Effective mass 10. A speed defect also enters v1 directly.
        expected = dict(initial=1-5/30, contact=3/30, balance=47/30,
                        displacement=-10/30, velocity=5/3-15/30, combined=1+7/3)
        for key, value in expected.items():
            self.assertAlmostEqual(result["means_nrad"][key], value)
        self.assertAlmostEqual(result["replay_minus_nodal_nrad"], 2/3)
        self.assertAlmostEqual(result["nodal_minus_corrected_nrad"], 0.)

    def test_missing_endpoint_and_start_speed(self):
        from benchmarks.fixture_increment import audit

        base = np.zeros((2, 3, 1))
        trial = base.copy()
        trial[0, 1] = 1.
        for path in (base[:1], trial):
            with self.assertRaises(ValueError):
                audit(None, [None], base, path, np.ones(1), 2., (0., 2.), 4., 0.)

    def test_tangent_return(self):
        from benchmarks.fixture_ramp_direction import frozen_return

        # h=2. Unit mass, bilateral spring one, zero mass damping.
        # Bulk 2 to 4, stop 1 to 3. Effective mass 6 to 11.
        unit = csr_matrix([[1.]])
        frames = [(4*unit, 3*unit)]
        force = np.array([11.])
        probe = np.ones(1)
        gate = (0., 2.)
        motion = []
        direct = propagate(unit, [(8*unit, 2*unit, force)], np.zeros(1), probe, 2., gate,
                           motion=motion)
        np.testing.assert_allclose(motion[1], np.ones((2, 1)))
        terms = frozen_return(unit, unit, (2*unit, unit), frames, [force], motion,
                              probe, 0., .5, 2., gate)
        for key, value in dict(fixed=11, elastic=-2, damping=-1, contact=-2).items():
            self.assertAlmostEqual(terms[key], value/18)
        self.assertAlmostEqual(sum(terms.values()), direct["windows"]["combined"]["mean_nrad"])

    def test_varying_contact_for_constant_bulk(self):
        from benchmarks.fixture_ramp_direction import frozen_return

        m = csr_matrix(np.diag([2., 1.]))
        bulk = csr_matrix([[3., 1.], [1., 4.]])
        frames = [(bulk, n*m) for n in [1., 2., 0.]]
        forces = [np.array([n, -2.]) for n in range(3)]
        probe = np.array([2., -1.])
        direct = [(k+s, .2*m+.3*k, f) for (k, s), f in zip(frames, forces)]
        motion = []
        gate = (.1, .65)
        run = propagate(m, direct, np.zeros(2), probe, .25, gate, motion=motion)
        terms = frozen_return(m, 0*m, frames[0], frames, forces, motion, probe, .2, .3, .25, gate)
        self.assertEqual(terms["elastic"], 0.)
        self.assertEqual(terms["damping"], 0.)
        self.assertNotEqual(terms["contact"], 0.)
        self.assertAlmostEqual(sum(terms.values()), run["windows"]["combined"]["mean_nrad"])
