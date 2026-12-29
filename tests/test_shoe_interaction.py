import unittest

from benchmarks.shoe_interaction import contrast


def series(p):
    return dict(frame="fixture", a=dict(nodes_m=[[0,0,0],[1,0,0],[0,1,0]], triangles=[[0,1,2]]),
                area_history=dict(window_s=[0,1], times_s=[0,1], signed_pressure_Pa=[[x]*3 for x in p]))


class Interaction(unittest.TestCase):
    def test_cancelling(self):
        a, b = series([1,-1]), series([-1,1])
        report = contrast([a,b,b,a])
        self.assertAlmostEqual(report["signed_interaction_m2_s"], 0.)
        self.assertAlmostEqual(report["squared_interaction_m2_s"], 2.)
        self.assertAlmostEqual(contrast([a,b,a,b])["squared_interaction_m2_s"], 0.)

    def test_different_domains(self):
        a = series([1,-1])
        with self.assertRaisesRegex(ValueError, "frame"):
            contrast([a,a,a,dict(a,frame="other")])
        b = series([-1,1])
        b["a"]["nodes_m"][1][0] = .5
        with self.assertRaisesRegex(ValueError, "coverage"):
            contrast([a,b,b,a])
