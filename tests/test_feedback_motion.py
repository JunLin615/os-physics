import unittest

import numpy as np

from benchmarks.feedback_precision import endpoints
from benchmarks.feedback_temperature import sweep


class Motion(unittest.TestCase):
    def setUp(self):
        self.layer = dict(n=2., thickness_nm=75., dn_dK=.0002, expansion_per_K=1e-5)
        self.args = (np.array([.4, .6]), np.array([[.5, .5, 0.], [0., .5, .5]]),
                     np.zeros(2), np.zeros(2), self.layer, 600.)

    def test_shared_piston(self):
        row = sweep(*self.args, [0]*3, [0]*3, axial_m=[1e-9]*6)
        np.testing.assert_allclose(row["sample_shift_rad"], np.array([-1, 1])*np.pi/150)
        self.assertGreater(row["shift_range_rad"][1], np.pi/150)

    def test_edge_and_temperature(self):
        row = sweep(*self.args, [30., -5., 1.], [.02, .03, -.01],
                    axial_m=[0., 0., 0., 3e-9, -2e-9, 0.])
        fields = dict(temperature_K=[300.]*3, structure=dict(
            displacement_m=[[0., 0., 0.]]*3, mid_edges=[[1, 0], [2, 1], [0, 2]],
            mid_displacement_m=[[0., 0., 0.]]*3))
        checks = endpoints(*self.args[:2], [0, 1, 2], fields, self.layer, 300., 600., row)
        self.assertEqual([r["parameter"] for r in checks], [-1, 1])
        for check in checks:
            self.assertLess(check["absolute_error"], 5e-16)

    def test_unresolved(self):
        for bad in ([0]*3, [np.nan]*6):
            with self.assertRaises(ValueError):
                sweep(*self.args, [0]*3, [0]*3, axial_m=bad)
        row = sweep(*self.args, [0]*3, [0]*3, axial_m=[1e-4]*6)
        self.assertIn("unresolved", row)
        self.assertNotIn("shift_range_rad", row)
