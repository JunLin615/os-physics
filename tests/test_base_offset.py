import unittest

import numpy as np

from benchmarks.base_critical import audit
from benchmarks.base_offset import compare


class Offset(unittest.TestCase):
    def test_timing_mesh_interaction(self):
        result = compare((1, 2), steps=3, offsets_s=(0., .001, -.001))
        coarse, fine = result["comparisons"]
        self.assertGreater(fine["ratio"], coarse["ratio"])
        self.assertGreater(np.max(np.abs(coarse["interaction_rad"])), 1e-6)
        np.testing.assert_array_equal(fine["mesh_rad"], np.zeros(6))
        for run in (coarse, fine):
            np.testing.assert_array_equal(run["clock_rad"][0], np.zeros(6))
            np.testing.assert_allclose(np.subtract(run["clock_rad"], fine["clock_rad"]),
                                       run["interaction_rad"], atol=1e-17)
            summed = (np.add(run["clock_rad"], run["mesh_rad"])
                      + run["interpolation_rad"] + run["integration_rad"])
            np.testing.assert_allclose(summed, run["total_rad"], atol=1e-17, rtol=0.)

        single = audit(1, 3, mass_per_s=result["mass_per_s"], offsets_s=(-.001,))
        expected = np.add(single["reference_rad"], single["total_rad"])
        np.testing.assert_allclose(np.add(result["fine_reference_rad"], coarse["total_rad"][2]),
                                   expected, atol=1e-17, rtol=0.)

    def test_invalid(self):
        for kwargs in (dict(divisions=[2, 1]), dict(divisions=[1]), dict(mass_per_s=None),
                       dict(offsets_s=[.001]), dict(offsets_s=[0., 0.]),
                       dict(offsets_s=[0., -.003]), dict(offsets_s=[0., .004]),
                       dict(offsets_s=[0., np.nan])):
            with self.assertRaises(ValueError):
                compare(**kwargs)
