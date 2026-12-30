import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


def example():
    return json.loads((Path(__file__).parents[1]/"examples/fin_gate.json").read_text())


class Gate(unittest.TestCase):
    def test_two_rate_field(self):
        # Full-span contact: rod mean and bead obey the same closed
        # pair regardless of conductivity or spatial nonuniformity.
        p = dict(span_m=[0.,1.], capacity_J_K=1., contact_W_K=1., lead_W_K=1.)
        gates = [[-1.,0.], [-1.,1.], [1.,1.01], [2.,4.], [0., 20.]]
        case = dict(kind="fin_gate", length_m=1., axial_W_m_K=.05, capacity_J_m_K=1.,
                    side_W_m_K=1., probes=[p], times_s=[0.,1.,2.],
                    power_W=[1.,-2.], windows_s=gates)

        def integral(t):
            def term(rate):
                return (t+np.expm1(-rate*t)/rate)/rate
            return (term(1)-term(3))/2 if t>0 else 0.

        def history(t):
            return integral(t)-3*integral(t-1)+2*integral(t-2)

        for nodes in (5, 9, 14, 18):
            for w, (l,r) in zip(solve(dict(case,nodes=nodes))["windows"], gates):
                error = abs(w["mean_K"][0]-(history(r)-history(l))/(r-l))
                self.assertLess(error, w["inversion_bound_K"][0]+1e-12)

    def test_finite_volume_refinement(self):
        a = example()
        expected = np.array(solve(a)["windows"][0]["mean_K"])
        del a["windows_s"]
        a.update(kind="fin_loaded", times_s=[0,20,20.2], power_W=[.1,.1])
        errors = []
        for n in (150,300):
            approx = [p["exposure_K"][1] for p in solve(dict(a,cells=n))["probes"]]
            errors.append(abs(expected-approx))
        self.assertTrue(np.all(errors[1] < errors[0]/3))

    def test_translation(self):
        a = example()
        a["windows_s"] = [[-1.,2.],[2.,4.]]
        after = solve(dict(a, times_s=[10.,90.], windows_s=[[9.,12.],[12.,14.]]))
        self.assertEqual(after, solve(a))

    def test_inputs(self):
        for bad in (dict(windows_s=[[3,3]]), dict(power_W=[]), dict(nodes=0),
                    dict(times_s=[1.,0.]), dict(probes=[])):
            with self.assertRaises(ValueError):
                solve(dict(example(), **bad))
