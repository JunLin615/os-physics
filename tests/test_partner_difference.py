import json
from pathlib import Path
import unittest

import numpy as np
from scipy.linalg import block_diag, expm

from benchmarks.shoe_partner_depth import body
from benchmarks.shoe_partner_face import chart, hat, split_contact
from benchmarks.shoe_partner_local_history import difference, study


def propagate(rows, grid, point, partner, time):
    """Independent physical-coordinate unit pulse in the first leg."""
    d, p, n = grid
    yz = chart(rows,p)[0][0]["yz_m"]
    a, b, left = body(yz,d,True,True,p)
    c, e, right = body(yz,d,False,True,p)
    right = right+len(a)
    capacity = block_diag(a,c)
    ids = np.r_[left,right]
    heat = np.zeros(len(capacity))
    heat[ids] = np.r_[.3*hat(point,p),.7*hat(partner,p)]
    state = np.linalg.solve(capacity,heat)
    matrices = split_contact(rows,dict(dt=.0005,source=np.zeros(4)),p,p,n)["contact"]
    values = []
    for j, contact in enumerate(matrices):
        if j+1 <= n*time:
            continue
        k = block_diag(b,e)
        k[np.ix_(ids,ids)] += contact
        dt = .0005*(j+1-max(j,n*time))/n
        state = expm(-dt*np.linalg.solve(capacity,k)) @ state
        if (j+1)%n == 0:
            for side in (left,right):
                corners = state[side[[0,p,-p-1,-1]]]
                values.extend([corners.mean(), corners @ [-.5,.5,-.5,.5]])
            values.append(capacity.sum(axis=0) @ state)
    return np.array(values)


class Difference(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        path = Path(__file__).parents[1]/"benchmarks/data/shoe_partner_reset.json"
        cls.rows = json.loads(path.read_text())["corrected"]

    def test_two_nonmatching_grids_and_clocks(self):
        a,b = (1,2,2),(2,3,3)
        bank,p,n = difference(self.rows,a,b)
        self.assertEqual((p,n),(6,6))
        point,other = np.array([.0011,.0038]),np.array([.0079,.0023])
        q = np.r_[.3*hat(point,p),.7*hat(other,p)]
        for t in (.07,.5,.94):
            j = int(n*t)
            z,u,m = bank[0][j]
            combined = m @ ((q @ u)*np.exp((j+1-n*t)*z))
            expected = (propagate(self.rows,b,point,other,t)
                        - propagate(self.rows,a,point,other,t))
            np.testing.assert_allclose(combined,expected,rtol=1e-10,atol=2e-10)

    def test_shared_work_and_storage(self):
        kwargs = dict(order=1,depth=1,divisions=1,resolution=1)
        plain = study(self.rows,**kwargs)
        result = study(self.rows,trial=(1,2,2),**kwargs)
        self.assertEqual(result["common_work_J"],[v["work_J"] for v in plain["history"]])
        for leg,ok in zip(result["trial_minus_baseline"],result["storage_zero_included"],strict=True):
            a,b = leg["storage_J"]
            self.assertEqual(ok,a <= 0 <= b)
            self.assertLessEqual(a,1.e-16)
            self.assertGreaterEqual(b,-1.e-16)
        with self.assertRaises(ValueError):
            study(self.rows,trial=(1,0,1),**kwargs)
