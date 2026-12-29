from collections import Counter
from itertools import combinations
import unittest
import numpy as np
from benchmarks.spacer import case, heat
from os_physics import solve


class Ring(unittest.TestCase):
    def test_boundary(self):
        for n in (3, 7, 16):
            result = solve(dict(kind="annulus", frame="bench", shape=[2,n,2],
                                inner_m=.01, outer_m=.02, height_m=.005,
                                start_rad=-.78, origin_m=[.1,.2,.3]))
            x = np.array(result["nodes_m"])
            self.assertEqual(len(x), 9*n)
            counts = Counter()
            opposite = {}
            for cell in result["tetrahedra"]:
                for tri in combinations(cell, 3):
                    key = tuple(sorted(tri))
                    counts[key] += 1
                    opposite[key] = next(i for i in cell if i not in tri)
            self.assertEqual(set(counts.values()), {1, 2})
            boundary = {key for key in counts if counts[key] == 1}
            for faces in result["faces"].values():
                for tri in faces:
                    key = tuple(sorted(tri))
                    boundary.remove(key)
                    a,b,c = x[tri]
                    self.assertLess(np.cross(b-a,c-a) @ (x[opposite[key]]-a), 0)
            self.assertFalse(boundary)
            self.assertAlmostEqual(result["volume_m3"]/result["circular_volume_m3"],
                                   np.sinc(2/n))

    def test_radial(self):
        reference = np.pi/np.log(2)
        coarse = heat(case(2, 12))
        fine = heat(case(8, 48))
        self.assertLess(abs(fine-reference), .011)
        self.assertGreater(abs(coarse-reference), .15)

    def test_bad(self):
        for change in (dict(inner_m=0), dict(outer_m=.005), dict(shape=[1,2,1])):
            with self.assertRaises(ValueError):
                solve(dict(dict(kind="annulus", frame="bench", shape=[1,6,1],
                                inner_m=.01, outer_m=.02, height_m=.005), **change))
