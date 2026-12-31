from importlib.util import find_spec
import unittest

import numpy as np

from os_physics import port_cameras


@unittest.skipUnless(find_spec("os_optics"),"optional OS Optics")
class Cameras(unittest.TestCase):
    def test_offset_rectangular_bins(self):
        # Constant plane wave. Orthogonal components of magnitude 3 and 4 V/m.
        ones = np.ones((6,7))
        plane = dict(ex=np.stack([3*ones,0*ones],axis=-1).tolist(),
                     ey=np.stack([0*ones,4*ones],axis=-1).tolist(),
                     dx_nm=1200,dy_nm=1600,n=1.,wavelength_nm=500.)
        request = dict(plane=plane,origin_nm=[23000,-46000])
        detector = dict(pixel_pitch_mm=[.0012,.0016],pixel_count=[7,6],
                        center_uv_mm=[.0266,-.042],fill_factor=.75)
        row = port_cameras.capture(request,250,.4,distance_m=.003,padding=1,detector=detector)
        expected = .4*25/500*1.2e-6*1.6e-6
        np.testing.assert_allclose(row["plane_W"],42*expected,rtol=1e-12)
        np.testing.assert_allclose(row["response"]["quantities"]["pixel_power_W"]["values"],
                                   .75*expected,rtol=1e-12)
        with self.assertRaisesRegex(ValueError,"fit"):
            port_cameras.capture(request,250,1,distance_m=.003,padding=1,
                                 detector=dict(detector,center_uv_mm=[0.,0.]))

    def test_internal_cavity(self):
        with self.assertRaisesRegex(ValueError,"internal"):
            port_cameras.solve(case=dict(spatial=dict(cavity={})),reflected={},transmitted={})
