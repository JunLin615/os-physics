import math
import unittest

import numpy as np

from os_physics import solve
from os_physics.shutter import synthesize


class DriveSpectrum(unittest.TestCase):
    def setUp(self):
        self.data = dict(base_m=[[0, 1e-6, 0], [4, 1e-6, 4e-6]],
                         transfer=[[1, 1, 0, 0, 0], [3, 3, 2, 0, 2]], delay_s=.125)
        self.spec = dict(lines_Hz=[1, 2, 3], inputs=dict(left=self.data))

    def test_phase_and_interpolation_before_product(self):
        result = synthesize(**self.spec)
        self.assertEqual(result["coverage"]["left"]["transfer_brackets_Hz"],
                         [[1, 1], [1, 3], [3, 3]])
        # (1+2i)*(2+i)*(-i) and (1+2i)*i*(-i)
        np.testing.assert_allclose(result["near_tones"][1], [2, 5e-6, 0], atol=1e-20)
        np.testing.assert_allclose(result["far_tones"][1], [2, 1e-6, 2e-6], atol=1e-20)

    def test_sum_before_exposure(self):
        self.spec["inputs"]["right"] = dict(base_m=[[1, 1e-6, 0], [3, 1e-6, 0]],
                                            transfer=[[1, 1, 0, 0, 0], [3, 1, 0, 0, 0]])
        case = dict(kind="shutter", frame="bench", source="synthetic", baseline_m=.1,
                    windows_s=[[0, .25, 0, .25]], spectrum=self.spec)
        result = solve(case)
        def integrate(f):
            gain = (f+(f-1)*1j) - (f-1)*1j
            z = 1e-6*((1+1j*f)*gain*np.exp(-2j*np.pi*f*.125)+1)
            return (z*np.expm1(.5j*np.pi*f)/(.5j*np.pi*f)).real
        angle = math.atan(sum(map(integrate, [1, 2, 3]))/.1)
        self.assertAlmostEqual(result["exposures"][0]["reading_rad"], angle, 18)
        with self.assertRaises(ValueError):
            solve(dict(case, near={}))

    def test_invalid_grids_and_coverage(self):
        for lines in ([], [1, 1], [0], [4], [2, 1], [float("nan")]):
            with self.assertRaises(ValueError):
                synthesize(**dict(self.spec, lines_Hz=lines))
        for key, value in (("base_m", [[1, 0, 1], [1, 1, 0]]),
                           ("transfer", [[2, 1, 1, 1]]), ("delay_s", float("inf"))):
            with self.assertRaises(ValueError):
                synthesize(lines_Hz=[1], inputs=dict(left=dict(self.data, **{key: value})))
