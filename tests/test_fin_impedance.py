import json
from pathlib import Path
import unittest

import numpy as np
from os_physics import solve


def matrix(case):
    r = solve(case)
    return np.array(r["real_K_W"]) + 1j*np.array(r["imag_K_W"])


class Impedance(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/fin_impedance.json").read_text())

    def test_unloaded(self):
        f = np.array([0, .005, 100])
        a = self.case
        z = matrix(dict(a, probes=[], frequency_Hz=f.tolist()))
        k = a["axial_W_m_K"]
        m = np.sqrt((a["side_W_m_K"] + 2j*np.pi*f*a["capacity_J_m_K"])/k)
        np.testing.assert_allclose(z[:, 0, 0], 1/(k*m*np.tanh(a["length_m"]*m)), rtol=1e-13)
        self.assertAlmostEqual(z[0, 1, 0], 1/(k*m[0]*np.sinh(a["length_m"]*m[0])))
        self.assertEqual(z[-1, 1, 0], 0.)  # exponentially small beyond double range

    def test_full_length_contacts(self):
        # Spatial integration closes exactly on the rod mean and both beads.
        a = self.case
        L = a["length_m"]
        for p in a["probes"]:
            p["span_m"] = [0., L]
        for z, f in zip(matrix(a), a["frequency_Hz"]):
            s = 2j*np.pi*f
            y = np.diag([L*(a["side_W_m_K"]+s*a["capacity_J_m_K"]), 0., 0.])
            for j, p in enumerate(a["probes"], 1):
                v = np.eye(3)[0]-np.eye(3)[j]
                y += p["contact_W_K"]*np.outer(v, v)
                y[j, j] += p["lead_W_K"]+s*p["capacity_J_K"]
            inverse = np.linalg.inv(y)
            np.testing.assert_allclose(z[2:], inverse[1:, [0,0,1,2]], rtol=2e-13)

    def test_reciprocity_and_loading(self):
        z = matrix(self.case)
        np.testing.assert_allclose(z, z.transpose(0,2,1), atol=1e-12)
        self.assertGreater(np.linalg.eigvalsh(z.real).min(), 0)
        a = dict(self.case, kind="fin_loaded", times_s=[0, 1e4], power_W=[1.])
        del a["frequency_Hz"]
        for n in (75, 150, 300):
            error = abs(z[0,2,0]-solve(dict(a, cells=n))["probes"][0]["bead_K"][1])
            if n > 75:
                self.assertLess(error, previous/3)
            previous = error

    def test_frequency(self):
        with self.assertRaises(ValueError):
            solve(dict(self.case, frequency_Hz=[-1]))
