from fractions import Fraction as Q
from itertools import product
import unittest

from os_physics.guide_face import probe, probe_range


class ProbeRange(unittest.TestCase):
    def test_vertices_and_breaks(self):
        radius = Q(3,2)
        for d in product((-2,-1,1,2),repeat=4):
            grid = [d[:2],d[2:]]
            for shared in (False, True):
                values = probe_range(3,7,grid,radius,shared=shared)
                if shared:
                    offsets = [(s,)*4 for s in [-radius,radius,*[-x for x in d if abs(x)<radius]]]
                else:
                    offsets = product((-radius,radius),repeat=4)
                samples = []
                for shift in offsets:
                    x = [a+b for a,b in zip(d,shift)]
                    samples.append(probe(3,7,[x[:2],x[2:]]))
                def span(rows):
                    return min(rows),max(rows)
                self.assertEqual(values["active"],span([len(r["active"]) for r in samples]))
                self.assertEqual(values["force_N"],span([r["force_N"] for r in samples]))
                centers = [r["center_m"] for r in samples if r["force_N"]]
                self.assertEqual(values["zero_possible"],len(centers)<len(samples))
                self.assertEqual(values["positive_center_m"],
                                 [span(axis) for axis in zip(*centers)] if centers else None)
                for axis in (0,1):
                    self.assertEqual(values["moment_N_m"][axis],
                                     span([r["moment_N_m"][axis] for r in samples]))

    def test_tangent(self):
        for shared in (True,False):
            result = probe_range(2,1,[[0,0],[0,0]],1,shared=shared)
            self.assertTrue(result["zero_possible"])
            self.assertEqual(result["active"],(0,4))
            self.assertEqual(result["positive_center_m"],
                             [(0,0) if shared else (Q(-1,2),Q(1,2))]*2)
        self.assertIsNone(probe_range(1,1,[[0]],0)["positive_center_m"])

    def test_bad_inputs(self):
        for radius in (-1,True,float("nan")):
            with self.assertRaises(ValueError):
                probe_range(1,1,[[1]],radius)


class PixelBudget(unittest.TestCase):
    def test_unequal_radii(self):
        from os_physics.guide_face import probe_budget
        terms = {"k":[[1,-2],[4,1]], "f":[[-1,0],[0,1]]}
        result = probe_budget(3,5,[[0,1],[3,4]],terms)
        self.assertEqual(result["corrected"],probe(3,5,[[0,3],[-1,2]]))
        self.assertEqual(result["radius_m"],[[2,2],[4,2]])
        bounds = result["magnitude_only"]
        values = [probe(3,5,[x[:2],x[2:]]) for x in
                  product((-2,2),(-1,3),(-1,7),(2,6))]
        self.assertEqual(bounds["active"],(1,4))
        for key in ("moment_N_m","center_m"):
            self.assertEqual(bounds["positive_center_m" if key=="center_m" else key],
                             [(min(v),max(v)) for v in zip(*(r[key] for r in values))])
        with self.assertRaises(ValueError):
            probe_budget(1,1,[[0]],terms)

    def test_grazing(self):
        from os_physics.guide_face import probe_budget
        result = probe_budget(1,1,[[1]],{"assembly":[[1]]})
        self.assertIsNone(result["corrected"]["center_m"])
        self.assertEqual(result["magnitude_only"]["active"],(0,1))
