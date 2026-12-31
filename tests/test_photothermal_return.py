import unittest

import numpy as np

from os_physics import examples, photothermal_return


class Return(unittest.TestCase):
    def test_overlap(self):
        e = np.array([[[1, -1]], [[1j, 1j]]])
        mode = np.array([[[1, 1]], [[0, 0]]])
        def read(m):
            return photothermal_return.receive(e, m, dx_m=.5, dy_m=2, impedance_ohm=2)
        self.assertEqual(read(mode)["collected_W"], 0)
        self.assertEqual(read(e)["collected_W"], 1)
        self.assertAlmostEqual(read(mode[::-1])["amplitude_sqrt_W"][1], 2**(-.5))

    def test_heating_and_reflection(self):
        job = examples.load("analysis/mirror_transient")
        del job["launches"]
        job["launch_scale"][0] = .25
        zero = [[[0,0]]]
        # 2 MV/m peak, impedance 400 ohm, one square micrometre.
        p = dict(source="synthetic", method="periodic_angular_spectrum", direction="forward",
                 status="propagated", plane=dict(n=1., wavelength_nm=500, dx_nm=1000, dy_nm=1000,
                    field_unit_v_m=1,ex=[[[2e6,0]]],ey=zero),
                 H_A_m=dict(x=zero,y=[[[5000,0]]],z=zero), ez_V_m=zero,
                 flux_z_W_m2=[[5e9]],origin_nm=[0,0],output_z_nm=0.)
        result = photothermal_return.solve(p, job, [.002,.001,-1e-6])
        self.assertAlmostEqual(result["launch_W"], .00125)
        self.assertGreater(result["thermal"]["steps"][0]["absorbed_J"], 0)
        r = result["reflected"]
        self.assertAlmostEqual(np.linalg.norm(r["request"]["plane"]["ex"]), 2e5)
        self.assertNotEqual(r["phase_rad"][0][0], 8*np.pi)

    def test_saved_plane(self):
        job = examples.load("analysis/coherent_return")
        r = photothermal_return.coherent_return(**job)
        self.assertAlmostEqual(r["waves"]["reverse"]["signed_W"],0.)
        self.assertAlmostEqual(r["launch_W"],.01)
        self.assertGreater(r["truncated_W"],0)
        self.assertEqual(r["reflected"]["unmapped_yx"],[])
        self.assertAlmostEqual(r["receiver"]["window_W"],.01*.2**2)
        phase = np.asarray(r["reflected"]["phase_rad"])[0]
        expected = -.02*np.exp(1j*phase).mean()
        self.assertAlmostEqual(complex(*r["receiver"]["amplitude_sqrt_W"]),expected)
