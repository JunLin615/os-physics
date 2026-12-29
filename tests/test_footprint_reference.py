import importlib.util
import unittest

import numpy as np

from benchmarks.footprint_reference import fixed_case, hex_transfer, reduce
from os_physics import solve


class FixedSensors(unittest.TestCase):
    def test_coordinates(self):
        for n in (1, 2):
            model = fixed_case(n, True)
            xyz = np.array(model["structure"]["nodes_m"])[model["observe"]]
            taps = np.asarray(model["exposure"]["footprints"])
            np.testing.assert_allclose(taps @ xyz, [[.03, .015, .02], [.105, .015, .02]])
            np.testing.assert_allclose(xyz[-9:].mean(axis=0), [0, .015, .01])
            if n == 1:
                reference = xyz
            else:
                np.testing.assert_allclose(xyz, reference)

    def test_projection_and_covariance(self):
        case = fixed_case(1, True, subdivisions=1)
        result = solve(case)
        u = np.array(result["transfer_real"])+1j*np.array(result["transfer_imag"])
        data, _ = reduce(case, result["frequencies_Hz"], u)
        for key, original in zip(("rigid_rad2", "residual_rad2", "cross_rad2"),
                                 ("rigid_rad2", "residual_rad2", "rigid_residual_rad2")):
            np.testing.assert_allclose(data[key], result["motion"][original][0][0], rtol=1e-11)
        np.testing.assert_allclose(data["psd_rad2_Hz"], result["exposures"][0]["linear_psd_rad2_Hz"])

    @unittest.skipUnless(importlib.util.find_spec("skfem"), "optional scikit-fem")
    def test_uniform_motion_and_antisymmetry(self):
        from benchmarks.shutter_reference import reference
        probes = np.array([[.03, .015, .02], [.12, .015, .02]])
        f, z = next(reference(1, [500.], 9e7))
        mode, u = hex_transfer(1, probes, [500.], grade=0.)
        np.testing.assert_allclose(mode, f, rtol=1e-8)
        np.testing.assert_allclose(u[0, :, 2, 0], z*1e6, rtol=1e-8)
        np.testing.assert_allclose(u[0, :, 2, 1], 0., atol=1e-9)
