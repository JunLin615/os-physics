from fractions import Fraction as Q
import unittest

import numpy as np

from os_physics._guide_ritz import Model
from os_physics._guide_stress import snapshot,space

from os_physics.guide_face import face, probe, probe_changes
from benchmarks.guide_ritz_errors import _grams


class GuideProbe(unittest.TestCase):
    def test_axes(self):
        out = probe(2,3,[[0,1],[-3,2]])
        self.assertEqual(out["active"],((0,1),(1,1)))
        self.assertEqual(out["force_N"],9)
        self.assertEqual(out["moment_N_m"],(Q(3,2),Q(9,2)))
        self.assertEqual(out["center_m"],(Q(1,6),Q(1,2)))

    def test_grazing(self):
        w,k,shift = Q(1,128),2**42,Q(1,2**80)
        u = Q(1,2**29)
        for n in (2,4,16):
            means,_,_ = face(w,k,n,[[u,u],[u,u]],nx=1,ny=0,free_m=-u,
                             axial_shift_m=[shift,0])
            out = probe(w,k,means)
            self.assertEqual(len(out["active"]),n*n//2)
            self.assertEqual(out["force_N"],k*w*w*shift/8)
            self.assertEqual(out["center_m"],(w*(1-Q(1,n*n))/3,0))
        self.assertIsNone(probe(1,1,[[0,0],[-1,0]])["center_m"])

    def test_uniform_trace_at_exact_clearance(self):
        gap = 2.**-29
        u = np.zeros((4,4))
        u[:2,:2] = gap
        for shift in (0.,2.**-80):
            model = Model(1/64,1/128,2.**36,2.**42,1.,0.,0.,0.,0.,shift*8192,0.)
            x,scale,rem = space(3,model)
            means = snapshot(3,x,scale,rem,16,0.,0.,0.,np.zeros((3,64)),
                             u.ravel(),gap,model)[0]
            reference = shift*(np.arange(16)+.5-8)/16
            np.testing.assert_allclose(means,np.broadcast_to(reference[:,None],means.shape),
                                       rtol=1.e-13)
            expected = 128 if shift else 0
            self.assertEqual(len(probe(model.width,model.stiffness,means)["active"]),expected)

    def test_grams(self):
        g = _grams(Q(2))
        self.assertEqual(g[0][0][0,1],Q(1,3))
        self.assertEqual(g[1][0][1,2],-1)
        self.assertEqual(g[1][1][3,3],10)

    def test_invalid(self):
        for grid in ([],[[1,2]],[[float("nan")]]):
            with self.assertRaises(ValueError):
                probe(1,1,grid)

    def test_swap_and_zero_intermediate(self):
        blank = [[0,0],[0,0]]
        out = probe_changes(2,1,[[1,0],[0,0]],
                            dict(remove=[[-1,0],[0,0]], add=[[0,0],[0,1]], noop=blank))
        a,b,c = out["contributions"].values()
        self.assertEqual((a["left"],b["entered"]),(1,1))
        self.assertEqual((a["force_N"],b["force_N"]),(-1,1))
        self.assertEqual(a["moment_N_m"],(Q(1,2),Q(1,2)))
        self.assertEqual(a["center_m"],(0,0))
        self.assertEqual(b["center_m"],(1,1))
        self.assertEqual(c["center_m"],(0,0))

    def test_clipping_permutations(self):
        from itertools import permutations
        errors = dict(up=2,down=-1,trim=Q(-1,2))
        parts = probe_changes(1,1,[[0]],{k:[[v]] for k,v in errors.items()})["contributions"]
        for source, part in parts.items():
            force = entered = left = Q()
            for order in permutations(errors):
                x = sum(errors[k] for k in order[:order.index(source)])
                y = x + errors[source]
                force += max(y,0)-max(x,0)
                entered += x <= 0 < y
                left += y <= 0 < x
            self.assertEqual(part["force_N"],force/6)
            self.assertEqual(part["entered"],entered/6)
            self.assertEqual(part["left"],left/6)
            self.assertIsNone(part["center_m"])

    def test_sources(self):
        self.assertEqual(probe_changes(1,1,[[1]],{})["contributions"],{})
        for bad in ([[1]], [[1,2],[3]], [[1,2],[3,float("inf")]]):
            with self.assertRaises(ValueError):
                probe_changes(1,1,[[0,0],[0,0]],dict(stage=bad))
