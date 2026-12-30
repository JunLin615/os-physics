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

    def test_supporting_planes(self):
        from os_physics._thermal_extrema import _support_volume
        # Two orthogonal shears. At barycentric sum t their score is
        # hypot(t,1-t), bounded below by t and by 1-t separately.
        field = np.zeros((4, 6))
        field[:2, 3] = field[2:, 4] = 1.
        for kind in ("strain", "tensor"):
            data = field if kind == "strain" else field/np.sqrt(3)
            score = np.ones(4)
            inner = _support_volume(score, data, np.ones(1), .25, kind)
            self.assertAlmostEqual(inner, 5/32)
            self.assertGreater(inner, _band_volume(score, data, np.ones(1), .25, kind)[0])
            self.assertEqual(_support_volume(score*0, data*0, np.ones(1), 0., kind), 1.)

    def test_principal_support(self):
        from os_physics._thermal_extrema import _support_volume
        data = np.zeros((4, 6))
        data[:2, 0] = data[2:, 1] = 1.
        for sign, kind in ((1, "tension"), (-1, "compression")):
            inner = _support_volume(np.ones(4), sign*data, np.ones(1), .25, kind)
            self.assertAlmostEqual(inner, 5/32)

    def test_disjoint_opposite_tails(self):
        from os_physics._thermal_extrema import _support_volume
        field = np.zeros((4, 6))
        field[:, 0] = [1., 1., -1., -1.]
        for kind in ("strain", "tensor"):
            for allowance, expected in ((0., 0.), (.5, 10/32), (1., 1.), (2., 1.)):
                volume = _support_volume(np.ones(4), field, np.ones(1), allowance, kind,
                                         paired=True)
                self.assertAlmostEqual(volume, expected)
        with self.assertRaises(ValueError):
            _support_volume(np.ones(4), field, np.ones(1), .5, "tension", paired=True)

    def test_no_overlap_across_directions(self):
        from os_physics._thermal_extrema import _support_volume
        field = np.zeros((4, 6))
        field[:2, 3] = field[2:, 4] = 1.
        volume = _support_volume(np.ones(4), field, np.ones(1), .25, "strain", paired=True)
        self.assertAlmostEqual(volume, 5/32)
        zero = _support_volume(np.zeros(4), field*0, np.ones(1), 0., "tensor", paired=True)
        self.assertEqual(zero, 1.)

    def test_global_signed_constant_and_ties(self):
        from os_physics._thermal_extrema import _global_band
        for sign, kind in ((1, "tension"), (-1, "compression")):
            rows = []
            for j, level in enumerate((-2., -3., -2.)):
                data = np.zeros((4, 6))
                data[:, :3] = sign*level
                rows.append((j, np.full(4, level), data, np.array([1.]), kind))
            band = _global_band(rows, 0.)
            self.assertEqual(band["peak_score_Pa"], -2.)
            self.assertEqual([c["cell"] for c in band["candidates"]], [0, 2])
            self.assertEqual(band["volume_inner_outer_m3"], [2., 2.])
            self.assertEqual(_global_band(rows, 1.)["volume_inner_outer_m3"], [3., 3.])
