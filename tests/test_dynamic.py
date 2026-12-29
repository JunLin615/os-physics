import unittest

import numpy as np

from os_physics import solve


# One axial DOF. k=1000 N/m, consistent free mass=1 kg, row sum=1.5 kg.
BAR = dict(kind="dynamic", nodes_m=[[0, 0], [1, 0]], fixed=[0, 1, 2, 4, 5],
           elements=[dict(nodes=[0, 1], E_Pa=1e6, rho_kg_m3=3000,
                          area_m2=.001, I_m4=1e-7)])


class DynamicTest(unittest.TestCase):
    def test_complex_compliance(self):
        w = np.array([0, np.sqrt(1000), 60])
        r = solve(dict(BAR, frequency_Hz=(w/(2*np.pi)).tolist(),
                       loads=[[0, 0, 0], [1, 0, 0]], load_scale=[1, 2, -1],
                       mass_damping_per_s=2, stiffness_damping_s=.003))
        u = np.array(r["relative_real_m_rad"]) + 1j*np.array(r["relative_imag_m_rad"])
        np.testing.assert_allclose(u[:, 1, 0], [1, 2, -1]/(1000 - w**2 + 5j*w))

    def test_base_coupling(self):
        r = solve(dict(BAR, frequency_Hz=[0, 10/(2*np.pi)],
                       base_m_s2=[[2, 0], [1, 0]]))
        u = np.array(r["relative_real_m_rad"])
        a = np.array(r["absolute_accel_real_m_rad_s2"])
        np.testing.assert_allclose(u[:, 1, 0], [-3/1000, -1.5/900])
        np.testing.assert_allclose(a[:, 0, 0], [2, 1])
        np.testing.assert_allclose(a[:, 1, 0], [2, 1+150/900])

    def test_step_convergence(self):
        errors = []
        for n in (50, 100, 200):
            t = np.linspace(0, .2, n+1)
            r = solve(dict(BAR, time_s=t.tolist(), base_m_s2=[-1, 0],
                           mass_damping_per_s=4))
            u = np.array(r["relative_m_rad"])[:, 1, 0]
            wd = np.sqrt(1000-4)
            expected = 1 - np.exp(-2*t)*(np.cos(wd*t) + 2/wd*np.sin(wd*t))
            errors.append(max(abs(u*1000/1.5 - expected)))
            np.testing.assert_allclose(r["absolute_accel_m_rad_s2"][0][1][0], .5)
        self.assertLess(errors[-1], .0005)
        self.assertGreater(min(np.array(errors[:-1])/errors[1:]), 3.8)

    def test_diagnostics(self):
        for args in [dict(time_s=[0, .1, .1]), dict(time_s=[0, 1], frequency_Hz=[0]),
                     dict(frequency_Hz=[np.sqrt(1000)/(2*np.pi)]),
                     dict(frequency_Hz=[1], mass_damping_per_s=-1),
                     dict(time_s=[0, .1], base_m_s2=[0])]:
            with self.assertRaises(ValueError):
                solve(dict(BAR, **args))
