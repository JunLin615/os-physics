from itertools import product
import unittest

import mpmath as mp

from os_physics import solve


def example():
    return dict(kind="thermal_pulses",capacity_J_K=[[2]],initial_rise_K=[-1],
                segments=[
                    dict(duration_s=1,conductance_W_K=[[2]],offsets_s=[.5,.5],
                         impulses_J=[[3],[-2]],support_s=[[0,1],[0,1]],max_rate_per_s=[2,2]),
                    dict(duration_s=1,conductance_W_K=[[4]],offsets_s=[.5],
                         impulses_J=[[-1]],support_s=[[0,1]],max_rate_per_s=[2]),
                    dict(duration_s=1,conductance_W_K=[[0]],offsets_s=[.25],impulses_J=[[4]])])


class DiagonalReference(unittest.TestCase):
    def test_independent_schedules(self):
        data = example()
        rows = solve(dict(data,diagonal_reference=True))["history"]
        bounds = [row.pop("diagonal_reference") for row in rows]
        self.assertEqual(rows,solve(data)["history"])
        with mp.workdps(80):
            def response(ends,rate):
                windows = [(0,.25),(.75,1)] if ends else [(.25,.75)]
                return sum(mp.quad(lambda x:mp.exp(rate*(x-1)),s) for s in windows)
            samples = [[],[],[]]
            for a,b,c in product((False,True),repeat=3):
                x = -mp.exp(-1)+3*response(a,1)-2*response(b,1)
                y = x*mp.exp(-2)-response(c,2)
                samples[0].append((x,(-1-2*x)/2))
                samples[1].append((y,(2*x-1-2*y)/4))
                samples[2].append((y+2,y+mp.mpf("1.5")))
            for bound,expected in zip(bounds,samples):
                for key,values in zip(("end_range_K","integral_range_K_s"),zip(*expected)):
                    lo,hi = bound[key][0]
                    self.assertLessEqual(lo,min(values))
                    self.assertGreaterEqual(hi,max(values))
                    self.assertAlmostEqual(lo,float(min(values)),places=14)
                    self.assertAlmostEqual(hi,float(max(values)),places=14)

    def test_unheated_and_impulses(self):
        data = dict(kind="thermal_pulses",diagonal_reference=True,capacity_J_K=[[1,0],[0,1]],
                    initial_rise_K=[1.,0.],segments=[dict(duration_s=1,conductance_W_K=[[0,0],[0,1]],
                                                         offsets_s=[0,1],impulses_J=[[1,0],[-3,0]])])
        record = solve(data)["history"][0]["diagonal_reference"]
        self.assertEqual(record["end_range_K"],[[-1,-1],[0,0]])
        self.assertEqual(record["integral_range_K_s"],[[2,2],[0,0]])
        data["capacity_J_K"][0][1] = 1.e-20
        with self.assertRaisesRegex(ValueError,"exactly diagonal"):
            solve(data)

    def test_reject(self):
        with self.assertRaises(ValueError):
            solve(dict(example(),diagonal_reference=1))
        case = example()
        case["segments"][0].pop("max_rate_per_s")
        with self.assertRaisesRegex(ValueError,"rate ceiling"):
            solve(dict(case,diagonal_reference=True))
