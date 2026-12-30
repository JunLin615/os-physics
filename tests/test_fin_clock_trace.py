import unittest

import numpy as np

from benchmarks.fin_clock_material import compare, material_box


class ClockTrace(unittest.TestCase):
    def test_whole_contact(self):
        probe = dict(span_m=[0., .1], capacity_J_K=.1, contact_W_K=.4, lead_W_K=.2)
        rod = dict(length_m=.1, axial_W_m_K=.003, side_W_m_K=2.,
                   capacity_J_m_K=3., probes=[probe])
        e = 1e-4
        for f in (0., .5):
            old = material_box(rod, f, e, 6)
            z, _, edge, rest = material_box(rod, f, e, 6, sharp=True)
            np.testing.assert_allclose(old[2], edge)
            # At DC the ratio is about .584. At .5 Hz it drops below .5.
            h = 2.+2*np.pi*f*3.
            decay = np.exp(-.2*np.sqrt(h/.003))
            point = (1+decay)/(1-decay)/np.sqrt(.003*h)
            expected = 3*e**2*(np.sqrt(2)/(1-e))**3*np.sqrt(point*(2.5+10/h))
            self.assertAlmostEqual(rest[0]/expected, 1., places=12)
            if f:
                self.assertLess(rest[0], old[3][0]/2)
            # Whole-span uniform contact admits an integrated two-node solution.
            s = 2j*np.pi*f
            loss = .2*(1-e/2)+.3*s*(1+e/3)
            exact = .4/((.4+loss)*(.6+.1*s)-.16)
            self.assertLess(abs(z[0]-exact), edge[0]+rest[0])

    def test_conditional_exclusion(self):
        result = compare(6e-5, sharp=True, coherent=True, check_lp=True)
        self.assertLess(max(result["controls"][0]["remainder_K_W"]), 3.1e-6)
        self.assertEqual(result["generated"]["pending"], 0)
        self.assertGreater(result["generated"]["smallest_excluded_lp_uK"], 1.)
