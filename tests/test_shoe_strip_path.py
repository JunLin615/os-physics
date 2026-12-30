import unittest

import numpy as np

from benchmarks.platen_feedback import _plate
from benchmarks.shoe_strip_feedback import study
from benchmarks.shoe_strip_path import path
from benchmarks.shoe_strip_transfer import replay, rocking
from os_physics import mesh


class ShoePath(unittest.TestCase):
    def test_one_endpoint(self):
        a = path(1, 1, force_level=0)
        b = study(bins=1, force_level=0)
        np.testing.assert_allclose(a["delta_force_N"], b["delta_force_N"], atol=1e-13)
        self.assertAlmostEqual(a["delta_work_J"], b["delta_work_J"], delta=1e-21)

    def test_two_segments_and_storage(self):
        a = path(2, 1, 2, force_level=0)
        self.assertTrue(a["converged"])
        self.assertTrue(a["trace"][-1]["pair_exceeded"])
        first, last = [s["heat"] for s in a["segments"]]
        for body in ("shoe", "platen"):
            self.assertEqual(first[body+"_rise_K"], last[body+"_K"])
        # Integrate the final P1 fields by equal-volume tetrahedra
        # and equal-area triangles. Total storage is 2 and 0.1 J/K.
        cells = mesh.solve([1]*3, [.02, .01, .01], "shoe")["tetrahedra"]
        faces = _plate(4)[1]
        shoe = 2*np.mean(np.array(last["shoe_rise_K"])[cells])
        plate = .1*np.mean(np.array(last["platen_rise_K"])[faces]-10.)
        self.assertAlmostEqual(shoe+plate, a["trace"][-1]["work_J"], delta=1e-14)
        self.assertGreater(shoe, .0001)
        self.assertLess(a["delta_force_N"][0], -.001)

    def test_fixed_chart_and_validation(self):
        rows = rocking()
        a, b = [replay(rows, bins=2, chords=c, fields=True, frozen=True,
                       slip=True, platen_K=10.) for c in (1, 3)]
        np.testing.assert_allclose(a["shoe_rise_K"], b["shoe_rise_K"], atol=1e-17, rtol=0.)
        with self.assertRaises(ValueError):
            replay(rows, platen_K=[0., 1.])
        with self.assertRaises(ValueError):
            path(2, 2, 0)
