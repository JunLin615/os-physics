import unittest

import numpy as np

from benchmarks.shoe_face import equations
from benchmarks.shoe_folds import geometry
from benchmarks.shoe_reach import actuator, prepare, pulse_times


class Preparation(unittest.TestCase):
    def test_signed_density_by_independent_increment(self):
        # Partial contact along this path. Use the transient step balance
        # and integrate the P1 source with the exact tetrahedral formula.
        target = np.array([301., 308., 302., 310., 301., 311., 300., 314.])
        density, forward = actuator(target, 1., fraction=.4)
        mesh = geometry(1)
        xyz = np.array(mesh["nodes_m"])
        q = density(.93)
        loads = np.zeros(8)
        for ids in mesh["tetrahedra"]:
            x = xyz[ids]
            volume = abs(np.linalg.det(x[1:]-x[0]))/6
            loads[ids] += volume*(sum(q[ids])+q[ids])/20
        slope = target-300
        start = .93*slope
        step = equations(start, consistent_fraction=.4)
        h = 1e-6
        required = (step(start+h*slope, h)[0]-step(start-h*slope, -h)[0])/(2*h)
        np.testing.assert_allclose(loads, required, atol=2e-8)
        np.testing.assert_allclose(forward(.93, np.r_[start, 0., 0.])[:-2],
                                   slope, atol=1e-11)

    def test_uniform_detached_energy(self):
        result = prepare([303.]*8)
        self.assertAlmostEqual(result["external_J"], 6.)
        self.assertEqual(result["bath_J"], 0.)
        np.testing.assert_allclose(result["density_W_m3"], 6e5)
        self.assertLess(result["max_sample_error_K"], 1e-10)

    def test_independent_edges(self):
        self.assertEqual(pulse_times(10., [2., -1.], [-4., 2.]),
                         [0., 14., 20., 28., 40., 50.])
        for d, w in (([9., -1.], [0., 0.]), ([0.], [-10.]),
                     ([0.], []), ([], []), ([float("nan")], [1.])):
            with self.assertRaises(ValueError):
                pulse_times(10., d, w)
