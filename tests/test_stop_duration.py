import unittest

import numpy as np

from benchmarks.stop_duration import profile, study
from benchmarks.stop_extension_face import case
from os_physics import solve


class StopDuration(unittest.TestCase):
    def test_velocity_and_concavity(self):
        result = study()
        bound = result["axial_acceleration_upper_m_s2"]
        self.assertLess(bound, 0)
        h = .0001
        for t in np.linspace(6., 8., 9):
            derivative = (profile(t+h, 128)-profile(t-h, 128))/(2*h)
            self.assertAlmostEqual(derivative[0], profile(t, 128)[1], delta=1e-16)
            self.assertLess(derivative[1], bound)

    def test_clipped_and_sampled(self):
        result = study()
        clipped, coarse, medium, fine = result["rows"]
        self.assertAlmostEqual(clipped["duration_s"], .070747339, places=8)
        self.assertEqual(coarse["duration_s"], 0.)
        self.assertEqual(medium["duration_s"], 0.)
        self.assertAlmostEqual(fine["duration_s"], .032100691, places=8)
        # Independent equilibrium just inside and outside both clipped crossings.
        for edge, sign in zip(clipped["positive_interval_s"], [1., -1.]):
            for dt in (-.005, .005):
                strain = profile(edge+dt, 128)[0]/.02e-6
                rise = (17.5-np.sqrt(17.5**2-8*strain))/4
                data = case(3, 1, None, 425.08, dict(equivalent_rise_K=float(rise)))
                load = solve(data)["stop_resultants"][0]["normal_force_N"]
                self.assertEqual(load < 0, dt*sign > 0)

    def test_clipped_to_observation_range(self):
        for row in study(gap_nm=300.)["rows"]:
            self.assertEqual(row["loaded_at_endpoints"], [True, True])
            self.assertEqual(row["duration_s"], 2.)
        self.assertIsNone(study(gap_nm=428.)["rows"][0]["positive_interval_s"])
