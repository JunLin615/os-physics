import json
from pathlib import Path
import unittest

import numpy as np
from scipy.linalg import expm

from os_physics import solve


def example(name):
    return json.loads((Path(__file__).parents[1]/f"examples/fin_{name}.json").read_text())


class LeadStorage(unittest.TestCase):
    def test_uniform_contact_wire_ladder(self):
        # Whole rod mean couples to a bead feeding a separate RC ladder.
        p = dict(span_m=[0.,1.], capacity_J_K=1., contact_W_K=1., lead_W_K=1.,
                 lead_capacity_J_K=2., lead_side_W_K=.5)
        a = dict(kind="fin_gate", length_m=1., axial_W_m_K=.1, capacity_J_m_K=1.,
                 side_W_m_K=1., probes=[p], times_s=[0.,2.], power_W=[1.],
                 windows_s=[[0.,2.]])
        goal = solve(a)["windows"][0]["mean_K"][0]
        errors = []
        for n in (8,16,32):
            # n equal links between the bead and a fixed cold end.
            dx = 1/n
            G = np.diag([1., .25*dx] + [.5*dx]*(n-1) + [0.])
            for j in range(n+1):
                diff = np.eye(n+2)[j]-np.eye(n+2)[j+1]
                G += np.outer(diff, diff)*(1 if j==0 else n)
            C = np.array([1., 1.+dx]+[2.*dx]*(n-1))
            A = np.zeros((n+3, n+3))
            A[:-2,:-2] = -G[:-1,:-1]/C[:,None]
            A[0,-1] = 1.
            A[-2,1] = 1.
            errors.append(abs(expm(A*2)[-2,-1]/2-goal))
        self.assertTrue(all(x/3>y for x,y in zip(errors,errors[1:])))

    def test_steady_and_harmonic(self):
        a = example("impedance")
        original = solve(a)
        a["probes"][0]["lead_capacity_J_K"] = .03
        with_mass = solve(a)
        self.assertEqual(original["real_K_W"][0], with_mass["real_K_W"][0])
        self.assertNotEqual(original["imag_K_W"][1], with_mass["imag_K_W"][1])

    def test_gate_sign(self):
        cold = solve(example("gate"))["windows"]
        warm = solve(example("wire_mass"))["windows"]
        self.assertLess(warm[0]["mean_K"][1], cold[0]["mean_K"][1])
        self.assertGreater(warm[-1]["mean_K"][1], cold[-1]["mean_K"][1])

    def test_disconnected(self):
        a = example("wire_mass")
        a["probes"][1]["lead_side_W_K"] = .1
        with self.assertRaises(ValueError):
            solve(a)
