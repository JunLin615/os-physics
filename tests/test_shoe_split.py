import unittest

from benchmarks.shoe_split import split, study


def series(start, end):
    return dict(frame="plate", a=dict(nodes_m=[[0,0,0],[1,0,0],[0,1,0]], triangles=[[0,1,2]]),
                area_history=dict(window_s=[0,1], times_s=[0,1],
                                  signed_pressure_Pa=[[start]*3, [end]*3]))


class Split(unittest.TestCase):
    def test_cancel(self):
        a, b = series(1,-1), series(-1,1)
        # Contrasts +1/-1, -1/+1, +1/-1 over equal half windows.
        row = split([a,b], [b,a], [a,b])
        self.assertAlmostEqual(row["stepping"]["squared_interaction_m2_s"], 2.)
        self.assertAlmostEqual(row["sampling"]["squared_interaction_m2_s"], 2.)
        self.assertAlmostEqual(row["total"]["squared_interaction_m2_s"], 0.)
        self.assertAlmostEqual(row["twice_inner_product_m2_s"], -4.)

    def test_reinforce(self):
        a, b = series(1,-1), series(-1,1)
        row = split([a,b], [a,a], [b,a])
        self.assertAlmostEqual(row["twice_inner_product_m2_s"], 1.)
        with self.assertRaises(ValueError):
            list(study(counts=(3,), dense=4))
