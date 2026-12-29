import unittest

from benchmarks.shoe_continuation import paths, successors, force


class Continuation(unittest.TestCase):
    def test_heat_balance(self):
        for start in (0., 4., 5., 8., 12., 20.):
            for dt in (.00002, .25, .5, 1.):
                for end in successors(start, dt):
                    work = 4e-7*(300+(start+end)/2)*(force(end)-force(start))
                    heating = .01*dt*force(end)*(20-end)
                    self.assertAlmostEqual(2*(end-start)-work, heating, places=10)

    def test_middle_continues(self):
        rows = paths()
        self.assertEqual(len(rows), 5)
        first, second = rows[3]
        self.assertAlmostEqual(first["end_K"], 308.835676, places=6)
        self.assertEqual(first["end_K"], second["start_K"])
        self.assertAlmostEqual(second["end_K"], 316.745839, places=6)
        self.assertLess(second["error_K"], 1e-6)
        self.assertLess(abs(second["error_N"]), 1e-4)
        self.assertEqual(successors(0., .25), [0.])

    def test_domain(self):
        for start, dt in ((-1., .1), (21., .1), (5., 0.)):
            with self.assertRaises(ValueError):
                successors(start, dt)
