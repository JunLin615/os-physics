import unittest

from benchmarks.shoe_separatrix import branches, trial


class ImplicitShoe(unittest.TestCase):
    def test_discrete_roots(self):
        rows = branches()
        self.assertEqual(len(rows), 3)
        for row in rows:
            t, force = row["temperature_K"], row["force_N"]
            self.assertAlmostEqual(2*(t-300), .01*force*(320-t), places=10)
            self.assertAlmostEqual(force, max(0., .4e-6*(t-305)/(1/5e8+1/3.5e8)), places=9)
        self.assertGreater(rows[1]["derivative"], 1.)
        self.assertLess(rows[2]["derivative"], 1.)
        self.assertEqual(len(branches(.25)), 1)

    def test_default_neighbors(self):
        for offset, index in ((0., 1), (-.01, 0), (.01, 2)):
            row = trial(.01, offset)
            self.assertLess(row["distances_K"][index], 1e-7)
            self.assertLess(abs(row["updated_residual_J"]), 1e-6)
        half = trial(.01, steps=2)
        self.assertEqual(half["final_K"], 300.)
