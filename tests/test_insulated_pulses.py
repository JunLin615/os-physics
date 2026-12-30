import unittest

import numpy as np
from scipy.linalg import expm

from os_physics.thermal_pulses import advance_insulated


class Insulated(unittest.TestCase):
    def test_disconnected_and_consistent(self):
        C = np.array([[3.,1.,0.],[1.,2.,0.],[0.,0.,4.]])
        K = np.array([[1.,-1.,0.],[-1.,1.,0.],[0.,0.,0.]])
        initial = [1.,2.,3.]
        times = [0.,.25,.5]
        heat = [[0.,1.,1.],[-1.,0.,2.],[2.,0.,0.]]
        end,area,error = advance_insulated(C,K,initial,.5,times,heat)
        A = np.zeros((6,6))
        A[:3,:3] = -np.linalg.solve(C,K)
        A[3:,:3] = np.eye(3)
        x = np.r_[initial,np.zeros(3)]
        for q,t in zip(heat,[.25,.25,0.]):
            x[:3] += np.linalg.solve(C,q)
            x = expm(t*A) @ x
        np.testing.assert_allclose(np.r_[end,area],x,rtol=1e-14)
        np.testing.assert_allclose(error,0,atol=2e-14)

    def test_scalar(self):
        end,area,error = advance_insulated([[2]],[[0]],[1],2,[1],[[4]])
        np.testing.assert_array_equal([end,area,error],[[3],[4],[0]])

    def test_leaks(self):
        for C,K in (([[1]],[[1]]),([[0]],[[0]]),([[1,0],[0,1]],[[1,-1],[-1,2]])):
            with self.assertRaises(ValueError):
                advance_insulated(C,K,[0]*len(C),1,[],[])

    def test_time_perturbation(self):
        from benchmarks.shoe_partner_rebalance import segment_snapshots
        K = np.zeros((8,8))
        K[:2,:2] = [[1,-1],[-1,1]]
        bank = dict(C=np.eye(8), K=K, ids=np.arange(8), ns=4,
                    dt=1., contact=np.zeros((1,8,8)))
        piece = dict(shoe_J=1., shoe_yz_m=[0.,0.], fraction=[0.,1.], bin=0,
                     nodes=[0,1,3], mean=dict(direction_bound=dict(time=[.25,.25],
                                                                  centre=[1.,0.,0.])))
        for midpoint,age in ((False,.75),(True,.5)):
            states = segment_snapshots(bank, [(0, 1., piece)],
                                       dict(plane=1,plate_plane=1,allocation=1),
                                       2,1,{},insulated=True,midpoint=midpoint)[0]
            self.assertAlmostEqual(states[-1,0]-states[-1,1],np.exp(-2*age))
            self.assertAlmostEqual(states[-1].sum(),2.)
