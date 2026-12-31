from itertools import combinations
import unittest

import numpy as np

from os_physics import examples, hot_etalon
from os_physics._etalon_backing import _membrane
from os_physics._film_trace import stiffness


class Seams(unittest.TestCase):
    def test_patch(self):
        # Constant strain cancels the applied prestress, including slope work.
        x = np.array([[0.,0,0],[1,0,0],[0,1,0],[1,1,0],[0,0,1]])
        faces = np.array([[0,1,3],[0,2,3]])
        cells = [list(f)+[4] for f in faces]
        edges = sorted({tuple(sorted(pair)) for c in cells for pair in combinations(c,2)})
        points = np.vstack([x,x[edges].mean(axis=1)])
        for z in (-.04,.04):
            model,ledger = _membrane(dict(order=2),x,faces,np.zeros(len(x)),
                thickness_m=.08,stress_Pa=[2.,0.,0.],elastic=dict(source="synthetic",E_Pa=20.,nu=0.),
                offset_m=z,slope_penalty=50)
            K = stiffness(x,cells,edges,points.size,**model["surface_membrane"])
            u = np.zeros_like(points)
            u[:,0] = -.1*points[:,0]
            F = np.zeros_like(points)
            F[:len(x)] = ledger["loads_N"]
            for e,f in ledger["midpoint_loads_N"]:
                F[len(x)+edges.index(tuple(e))] = f
            np.testing.assert_allclose(K@u.ravel(),F.ravel(),atol=1e-15)
            np.testing.assert_allclose(K.toarray(),K.T.toarray(),atol=1e-15)
            # Integral of constant normal stress times signed curvature.
            self.assertAlmostEqual(F[:,2]@(points[:,0]**2/2),z*.08*2)
            # Linear kink |x-y| has no element curvature. Interior edge
            # gradient jump contributes distributional dxx integral = 2.
            self.assertAlmostEqual(F[:,2]@abs(points[:,0]-points[:,1]),2*z*.08*2)

    def test_thermal(self):
        job = examples.load("analysis/hot_backing")
        b = job["spatial"]["backing"]
        job["spatial"] = dict(backing=b)
        m = b["membrane"] = dict(thickness_m=1e-7,stress_Pa=[1e8,0,0],
            elastic=dict(source="synthetic",E_Pa=70e9,nu=.23),offset_m=-5e-8)
        rms = []
        for p in (10,100,1000):
            m["slope_penalty"] = p
            r = hot_etalon.solve(**job)["steps"][0]["backing"]["membrane"]
            rms.append(r["seams"]["rms_slope_jump"])
            self.assertEqual(r["seams"]["edges"],1)
            np.testing.assert_allclose(r["force_N"],0,atol=1e-19)
            np.testing.assert_allclose(r["moment_Nm"],0,atol=1e-25)
        self.assertTrue(rms[0]>rms[1]>rms[2]>0)
        m["slope_penalty"] = -1
        with self.assertRaisesRegex(ValueError,"penalty"):
            hot_etalon.solve(**job)

    def test_stress(self):
        job = examples.load("analysis/hot_backing")
        b = job["spatial"]["backing"]
        job["spatial"] = dict(backing=b)
        b["membrane"] = dict(thickness_m=1e-7,stress_Pa=[1e8,0,0],
            elastic=dict(source="synthetic",E_Pa=70e9,nu=0.),offset_m=-5e-8,slope_penalty=100)
        job["coupling"][0].update(strain_plane="film",plane_stress_nu=.25)
        row = hot_etalon.solve(**job)["steps"][0]
        r = row["backing"]["membrane"]
        high = np.asarray(r["high_stress_Pa"])
        low = np.asarray(r["low_stress_Pa"])
        C = [70e9,70e9,35e9]
        np.testing.assert_allclose(high,[1e8,0,0]+C*np.asarray(row["backing"]["strain_xy"]))
        centre = np.asarray(r["centre_strain_xy"])
        np.testing.assert_allclose((high+low)/2,[1e8,0,0]+C*centre)
        np.testing.assert_allclose(np.asarray(row["layers"][0]["thickness_m"])/5e-6-1,
                                   -centre[...,:2].sum(axis=-1)/3,atol=2e-16)
