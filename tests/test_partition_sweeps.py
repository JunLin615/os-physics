"""Crossing material paths with disjoint initial and final images."""
import unittest

import numpy as np
from scipy.integrate import quad

from test_partition_auto import job
from test_partition_remesh import run, bore


def swap(reverse=False):
    def pads(z):
        nodes = []
        for sign in (-1,1):
            x = sign*(4*z-3)
            nodes.extend([[x,0,z],[x+z,0,z],[x,z,z],[x,0,z-.2]])
        return dict(frame="bench", nodes_m=nodes, tetrahedra=[[2,1,0,3],[6,5,4,7]],
                    faces=dict(top=[[0,1,2],[4,5,6]]),cell_regions=["A"]*2,
                    cell_bodies=["bar"]*2)
    old,new = pads(1.),pads(.5)
    case = job(new,old) if reverse else job(old,new)
    case["edits"][0]["radial_origins_m"]["top"] = dict(
        before=["left","right"],after=["left","right"],
        centers_m=dict(left=[3,0,0],right=[-3,0,0]))
    return case


class Sweeps(unittest.TestCase):
    def test_crossing(self):
        # Two right triangles of leg z, offset horizontally by |8z-6|.
        # The common right triangle vanishes outside [2/3,6/7].
        expected = quad(lambda z: .5*(z-abs(8*z-6))**2,2/3,6/7,points=[.75])[0]
        for reverse in (False,True):
            gauge = run(swap(reverse))
            audit = gauge["sweep_overlap"]
            self.assertEqual(audit["unresolved"],[])
            self.assertAlmostEqual(audit["pair_sum_m3"],expected,13)
            hit, = audit["intersections"]
            self.assertEqual(hit["fragments"],[0,1])
            self.assertEqual(hit["directions"],["advance" if reverse else "retreat"]*2)
            self.assertAlmostEqual(gauge["materials"]["A"]["lost_m2"],0.,13)
            x,y,z = hit["centroid_m"]
            self.assertGreater(min(y,x-abs(4*z-3),z-x-y-abs(4*z-3)),0.)

    def test_disjoint(self):
        audit = run(bore())["sweep_overlap"]
        self.assertEqual(audit["unresolved"],[])
        self.assertEqual(audit["pair_sum_m3"],0.)

    def test_limit(self):
        case = swap()
        request = case["edits"][0]["radial_origins_m"]["top"]
        request["max_sweep_pair_sum_m3"] = -.01
        with self.assertRaisesRegex(ValueError,"nonnegative"):
            run(case)
        request["max_sweep_pair_sum_m3"] = 0.
        with self.assertRaisesRegex(ValueError,"sweep overlap on top"):
            run(case)
        request["max_sweep_pair_sum_m3"] = .02
        self.assertEqual(run(case)["sweep_overlap"]["max_sweep_pair_sum_m3"],.02)

    def test_rotation(self):
        from scipy.spatial.transform import Rotation
        rot = Rotation.from_rotvec([.31,-.7,1.2]).as_matrix()
        def move(x):
            return (.01*np.asarray(x) @ rot+[1,2,3]).tolist()
        case = swap()
        for mesh in [case["reference"],case["edits"][0]["rebuilt"]]:
            mesh["nodes_m"] = move(mesh["nodes_m"])
        centers = case["edits"][0]["radial_origins_m"]["top"]["centers_m"]
        for k in centers:
            centers[k] = move(centers[k])
        # Clipping transformed faces can subdivide the same physical intersection.
        def moments(case):
            audit = run(case)["sweep_overlap"]
            self.assertEqual(audit["unresolved"],[])
            hits = audit["intersections"]
            return audit["pair_sum_m3"],np.average([h["centroid_m"] for h in hits],
                                                   axis=0,weights=[h["volume_m3"] for h in hits])
        v,a = moments(swap())
        w,b = moments(case)
        np.testing.assert_allclose(move(a),b,rtol=1e-12)
        self.assertAlmostEqual(v,w*1e6,12)

    def test_mixed(self):
        case = swap()
        a = case["reference"]["nodes_m"]
        b = case["edits"][0]["rebuilt"]["nodes_m"]
        a[4:],b[4:] = b[4:],a[4:]
        gauge = run(case)
        self.assertAlmostEqual(gauge["materials"]["A"]["swept_m3"],0.)
        hit, = gauge["sweep_overlap"]["intersections"]
        self.assertEqual(hit["directions"],["retreat","advance"])
        self.assertAlmostEqual(hit["volume_m3"],1/56,13)
