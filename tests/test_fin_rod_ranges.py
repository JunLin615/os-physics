import itertools
import unittest

import numpy as np

from benchmarks.fin_304 import case, reference
from os_physics import solve


def matrix(report):
    return np.array(report["real_K_W"])+1j*np.array(report["imag_K_W"])


class RodRanges(unittest.TestCase):
    def setUp(self):
        self.a = case(*reference(293.15))
        self.ranges = {k:[self.a[k]*(1-u),self.a[k]*(1+u)] for k,u in
                       (("capacity_J_m_K",.05),("axial_W_m_K",.02),("side_W_m_K",.03))}

    def test_vertices(self):
        self.a["frequency_Hz"].insert(0,0.)
        probe = [dict(contact_W_K=[.009,.011]),{}]
        r = solve(dict(self.a,rod_ranges=self.ranges,probe_ranges=probe))
        for vals in itertools.product(*self.ranges.values(),[.009,.011]):
            self.a["probes"][0]["contact_W_K"] = vals[-1]
            actual = solve(dict(self.a,**dict(zip(self.ranges,vals))))
            self.assertTrue(np.all(abs(matrix(actual)-matrix(r))<=r["radius_K_W"]))

    def test_capacity_dc(self):
        self.a.update(frequency_Hz=[0.,.02],probes=[])
        del self.ranges["axial_W_m_K"],self.ranges["side_W_m_K"]
        r = solve(dict(self.a,rod_ranges=self.ranges))
        self.assertEqual(np.max(r["radius_K_W"][0]),0.)
        self.assertGreater(np.min(r["radius_K_W"][1]),0.)

    def test_signed_gate(self):
        del self.a["frequency_Hz"]
        self.a.update(kind="fin_gate",times_s=[0,2,3],power_W=[.1,-.2],
                      windows_s=[[1,4]],nodes=24)
        ref = solve(dict(self.a,rod_ranges=self.ranges))["windows"][0]
        for i in (0,1):
            r = solve(dict(self.a,**{k:v[i] for k,v in self.ranges.items()}))["windows"][0]
            self.assertTrue(np.all(abs(np.subtract(r["mean_K"],ref["mean_K"]))
                                   <ref["parameter_bound_K"]))

    def test_codes(self):
        for k in ("kind","frequency_Hz"):
            del self.a[k]
        a = dict(kind="fin_codes",rod=self.a,timer=dict(period_us=1000000,
                 latency_us=[[0,0]],clear_us=[]),times_us=[0,5000000],power_W=[.001],
                 terms=[[0,0,0,1000000,-1],[0,0,1000000,1000000,1]],
                 quantum_K=.001,ambient_C=20.)
        nominal = solve(a)
        self.a["rod_ranges"] = self.ranges
        r = solve(a)
        lo,hi = r["mean_contrast_K"]
        self.assertLess(lo,nominal["mean_contrast_K"][0])
        self.assertGreater(hi,nominal["mean_contrast_K"][1])
        self.assertGreater(r["bias_bound_K"][0],nominal["bias_bound_K"][0])

    def test_invalid(self):
        for bad in (dict(length_m=[.1,.2]),dict(side_W_m_K=[0,1]),dict(capacity_J_m_K=[1,2])):
            with self.assertRaises(ValueError):
                solve(dict(self.a,rod_ranges=bad))

    def test_joint_ratio(self):
        ref = solve(dict(self.a,rod_ranges=self.ranges,response_ratio=[3,2,0]))
        for j,(x,y,r) in enumerate(ref["response_ratio"]):
            z = matrix(ref)[j]
            p,q = [row[0] for row in ref["radius_K_W"][j][2:]]
            self.assertLess(r,(q+p*abs(complex(x,y)))/(abs(z[2,0])-p))
        for vals in itertools.product(*self.ranges.values()):
            z = matrix(solve(dict(self.a,**dict(zip(self.ranges,vals)))))
            for m,(x,y,r) in zip(z,ref["response_ratio"]):
                self.assertLess(abs(m[3,0]/m[2,0]-complex(x,y)),r)

    def test_identity_and_zero(self):
        r = solve(dict(self.a,rod_ranges=self.ranges,response_ratio=[2,2,0]))
        for x,y,s in r["response_ratio"]:
            self.assertAlmostEqual(x,1.)
            self.assertAlmostEqual(s,0.)
        with self.assertRaises(ValueError):
            solve(dict(self.a,response_ratio=[1,2,8]))
