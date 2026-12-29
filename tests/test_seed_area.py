import unittest

from benchmarks.shoe_branches import model
from benchmarks.shoe_history import request
from os_physics.stop_starts import _disagreement, compare


class Area(unittest.TestCase):
    def test_equal_area(self):
        face = dict(points_m=[[0,0,0],[1,0,0],[0,1,0]], faces=[[0,1,2]])
        p = [-1,3,-1]
        self.assertAlmostEqual(_disagreement(face, p, [-1,-1,3]), .3125)
        self.assertAlmostEqual(_disagreement(face, p, [0]*3), .28125)
        self.assertEqual(_disagreement(face, p, p), 0.)

    def test_warm_branch(self):
        case = model(1,0.)
        settings = dict(depth=0, spread_K=100., spread_N=1e9, spread_m2=5e-5)
        run = compare(case, [0.,15e6], settings)
        self.assertFalse(run["complete"])
        self.assertEqual(run["attempts"][0]["reason"], "area_disagreement")
        self.assertAlmostEqual(run["attempts"][0]["pairs"][0]["disagreement_m2"], 1e-4)
        for bad in (-1, True, None):
            with self.assertRaises(ValueError):
                compare(case, [0.,15e6], dict(settings, spread_m2=bad))

    def test_refine(self):
        r = compare(**request(), limits=dict(disagreement_m2=0.))
        self.assertFalse(r["within_changes"])
        d = r["changes"][0]["disagreement_m2"]
        self.assertEqual(d["time_s"], 1.)
        self.assertGreater(d["absolute"], 0.)
