import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics._thermal_extrema import _fraction, _band_volume, _invariants


class PeakVolume(unittest.TestCase):
    def test_closed_cut(self):
        self.assertEqual(_fraction([0.]*4), 1.)
        self.assertEqual(_fraction([0., 0., 0., -1.]), 0.)
        self.assertAlmostEqual(_fraction([1., -1., -1., -1.]), .125)
        # Two positive vertices give the Beta(2,2) tail from 1/3.
        self.assertAlmostEqual(_fraction([2., 2., -1., -1.]), 20/27)

    def test_opposite_tied_uniaxial(self):
        # |2u-1| >= 1/2 on u <= 1/4 or u >= 3/4. The two
        # anchor regions are disjoint. The interpolant is constant.
        stress = np.zeros((4, 6))
        stress[:, 0] = [1., 1., -1., -1.]
        score = _invariants(stress)[2]
        v = _band_volume(score, stress, np.ones(1), .5, "tensor")
        self.assertAlmostEqual(v[0], 5/32)
        self.assertLess(v[0], 10/32)
        self.assertEqual(v[1], 1.)

    def test_signed_principal(self):
        field = np.zeros((4, 6))
        field[:, :3] = np.array([[1.], [0.], [0.], [0.]])
        for sign, kind in ((1, "tension"), (-1, "compression")):
            v = _band_volume(field[:, 0], sign*field, np.ones(1), .5, kind)
            np.testing.assert_allclose(v, [.125]*2)

    def test_hidden_gradient(self):
        case = Path(__file__).resolve().parents[1]/"examples/thermal_solid.json"
        result = solve(dict(json.loads(case.read_text()), peak_band_Pa=1e4))
        cells = result["mechanics"]["stress_extrema"]["cells"]
        def volumes(key):
            return np.sum([c[key]["near_peak"]["volume_inner_outer_m3"] for c in cells], axis=0)
        # Hydrostatic slope of 14 MPa over one sixth of the block
        # on either side of the hottest plane.
        np.testing.assert_allclose(volumes("principal_min"), 2e-6/3/1400, rtol=1e-10)
        np.testing.assert_allclose(volumes("von_mises_max"), 2e-6, rtol=1e-13)
