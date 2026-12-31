import unittest
import numpy as np
from os_physics import aperture_waves, examples, instrument


def packet(e,h,pitch=125.):
    def pair(a):
        return np.stack((a.real,a.imag),axis=-1).tolist()

    return dict(source="synthetic", status="propagated", method="vector_half_space",
                origin_nm=[0,0], output_z_nm=0., flux_z_W_m2=(.5*np.cross(e,h.conj())[...,2].real).tolist(),
                plane=dict(ex=pair(e[...,0]), ey=pair(e[...,1]), n=1., field_unit_v_m=1,
                           wavelength_nm=500, dx_nm=pitch, dy_nm=pitch),
                ez_V_m=pair(e[...,2]), H_A_m={k:pair(h[...,i]) for i,k in enumerate("xyz")})


class Angular(unittest.TestCase):
    def test_interference(self):
        # A normal wave and a tilted TE wave beat across x. Independent
        # counterpropagating TM wave travels in the yz plane.
        y,x = np.indices((8,8))
        z = np.sqrt(.75)
        a = np.exp(2j*np.pi*x/8)[...,None]
        b = np.exp(2j*np.pi*y/8)[...,None]
        e = [0,1,0]+a*[0,1,0]+b*[0,z,.5]
        h = [-1,0,0]+a*[-z,0,.5]+b*[1,0,0]
        p = packet(e,h)
        out = aperture_waves.solve(p, impedance_ohm=1., forward_m=125e-9, reverse_m=250e-9)
        self.assertLess(out["peak_E_error_V_m"],1e-14)
        self.assertLess(out["peak_H_error_A_m"],1e-14)
        phase = a[...,0]*np.exp(.5j*np.pi*(z-1))
        np.testing.assert_allclose(out["forward"]["flux_z_W_m2"], .5*(1+z)*(1+phase.real))
        np.testing.assert_allclose(out["reverse"]["flux_z_W_m2"], -.5*z)
        ey = np.asarray(out["reverse"]["plane"]["ey"])
        np.testing.assert_allclose(ey[...,0]+1j*ey[...,1], b[...,0]*z*np.exp(1j*np.pi*z))
        self.assertAlmostEqual(out["input_W"]*1e12,.5)
        lens = examples.load("analysis/mirror_transient")["lens"]
        opts = dict(translation_m=[.002,.001,-.001],frame="cell")
        spot = instrument.aperture_spot(lens,out["forward"],**opts)
        self.assertAlmostEqual(spot["launch_W"]*1e12,.5*(1+z))
        with self.assertRaises(ValueError):
            instrument.aperture_spot(lens,out["reverse"],**opts)

    def test_evanescent(self):
        a = np.array([[1.,-1.]])[...,None]
        e = a*[0,1,0]
        h = a*[-1j*np.sqrt(3.),0,-2.]
        out = aperture_waves.solve(packet(e,h), impedance_ohm=1., forward_m=50e-9)
        self.assertEqual(out["evanescent_bins"],1)
        self.assertAlmostEqual(out["forward"]["plane"]["ey"][0][0][0], np.exp(-.2*np.pi*np.sqrt(3)))
        self.assertLess(out["peak_H_error_A_m"],1e-14)
        p = packet(e,h,250.)
        dropped = aperture_waves.solve(p, impedance_ohm=1.)
        self.assertEqual(dropped["omitted_bins"],1)
        self.assertAlmostEqual(dropped["peak_E_error_V_m"],1.)
        p["flux_z_W_m2"][0][0] = 1.
        with self.assertRaisesRegex(ValueError,"flux"):
            aperture_waves.solve(p)
