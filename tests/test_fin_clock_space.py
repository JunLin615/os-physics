from fractions import Fraction as Q
import unittest
from unittest.mock import patch

import mpmath
import numpy as np

from benchmarks.fin_clock_space import _sqrt, audited_ports
from benchmarks.fin_galerkin import ports


def fixture():
    probe = dict(span_m=[0., .1], capacity_J_K=.1, contact_W_K=.4,
                 lead_W_K=.2, lead_capacity_J_K=.3)
    return dict(length_m=.1, axial_W_m_K=.003, side_W_m_K=2.,
                capacity_J_m_K=3., probes=[probe])


def exact(rod, f):
    # Integrated rod balance and exact grounded lead admittance.
    mp = mpmath.mp.clone()
    mp.dps = 70
    p = rod["probes"][0]
    s = 2j*mp.pi*f
    w, u, g = map(mp.mpf, (p["lead_W_K"], p["lead_capacity_J_K"], p["contact_W_K"]))
    z = mp.sqrt(s*u/w)
    admittance = w*z/mp.tanh(z) if f else w
    loss = (rod["side_W_m_K"]+s*rod["capacity_J_m_K"])*rod["length_m"]
    return g/((g+loss)*(g+admittance+s*p["capacity_J_K"])-g*g)


class FinClockSpace(unittest.TestCase):
    def test_full_span_with_lead(self):
        rod = fixture()
        for f in (0., .5):
            actual = exact(rod, f)
            for degree in (1, 6, 12):
                z, bound = audited_ports(rod, f, degree, max_length=.021, wire_cells=3)
                self.assertLess(abs(actual-complex(z[0])), bound[0])
            self.assertLess(bound[0], 1e-8)

    def test_wrong_trial_still_enclosed(self):
        rod = fixture()
        trial = ports(rod, .5, 8, return_trial=True)
        trial[0] += .002j
        with patch("benchmarks.fin_clock_space.ports", return_value=trial):
            z, bound = audited_ports(rod, .5, 8)
        error = abs(exact(rod, .5)-complex(z[0]))
        self.assertGreater(error, .0019)
        self.assertLess(error, bound[0])

    def test_root_outward(self):
        for x in (Q(), Q(1, 3), Q(1, 2**2000), Q(2**400, 5)):
            self.assertGreaterEqual(_sqrt(x)**2, x)

    def test_overlapping_contacts(self):
        rod = fixture()
        rod["probes"].append(dict(span_m=[.035, .065], capacity_J_K=.03,
                                  contact_W_K=.2, lead_W_K=.1))
        z, radius = audited_ports(rod, .3, 6, max_length=.02)
        y, check = audited_ports(rod, .3, 9, max_length=.013)
        self.assertTrue(np.all(abs(y-z) <= radius+check))
        self.assertTrue(np.all(check < radius))
