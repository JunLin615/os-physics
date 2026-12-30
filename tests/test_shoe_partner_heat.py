import unittest

import numpy as np

from benchmarks.shoe_strip_balance import stroke
from benchmarks.shoe_strip_transfer import replay


class PartnerHeat(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cuts = [[-.001, .999, -1.001, -.001]]
        cls.rows = stroke([0., 20e-6, 0.], entry=True, ramp=True, level=0,
                          force_fronts=cls.cuts, sample_normal=True, platen=dict(E_Pa=7e9),
                          rock_rad=[-2e-5, 2e-5, -2e-5], lifts_m=[-.5e-6]*3, repartner=True)

    def test_pressure_integral_and_local_energy(self):
        for j in (1, 2):
            r = replay(self.rows[:j+1], bins=2, fronts=self.cuts, slip=True, local=True)
            start, end = [s["partner"] for s in self.rows[j-1:j+1]]
            areas = end["area_m2"]
            total = 0.
            for w, a, b in zip(areas, start["signed_Pa"], end["signed_Pa"]):
                if min(a, b) >= 0.:
                    total += w*(a+b)/2
                elif max(a, b) > 0.:
                    total += w*max(a, b)**2/(2*abs(a-b))
            self.assertAlmostEqual(total*.01*.001, r["target_J_K"], delta=1e-17)
            self.assertGreater(r["work_J"], .00016)
            self.assertAlmostEqual(r["work_J"], r["shoe_storage_J"]+r["platen_storage_J"]
                                   +r["uncovered_J"], delta=1e-16)
            for row in r["local"]["bins"]:
                for side in ("shoe", "platen"):
                    np.testing.assert_allclose(row[side]["residual_J"], 0., atol=1e-17)

    def test_reject_changed_rule(self):
        for opts in (dict(), dict(fronts=self.cuts, level=1)):
            with self.assertRaises(ValueError):
                replay(self.rows, **opts)
