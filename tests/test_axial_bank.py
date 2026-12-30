import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class Bank(unittest.TestCase):
    def setUp(self):
        path = Path(__file__).resolve().parents[1]/"examples"/"axial_bank.json"
        self.case = json.loads(path.read_text())

    def test_rotation_closes_the_opposite_contact(self):
        out = solve(self.case)
        np.testing.assert_allclose(out["compression_N"], [67, 0, 23])
        self.assertAlmostEqual(out["rotation_rad"], -44e-6)
        self.assertAlmostEqual(out["translation_m"], 225e-9)
        self.assertLess(out["residual_m"], 1e-19)
        self.assertAlmostEqual(out["signed_slack_m"][1], 125e-9)
        self.assertAlmostEqual(out["spring_energy_J"], 32.35e-6)

    def test_manufactured_open_and_closed(self):
        rng = np.random.default_rng(1234)
        for n in range(1, 9):
            x = rng.uniform(-.01, .01, n)
            k = rng.uniform(1e8, 4e8, n)
            for scale in (1., 1e-10):
                load = scale*rng.uniform(-100., 100., n)
                f = load.clip(min=0.)
                free = f.sum()/4e8+(f@x)*x/10000+load/k
                out = solve(dict(self.case, offset_m=x.tolist(), local_N_m=k.tolist(),
                                 free_overlap_m=free.tolist()))
                np.testing.assert_allclose(out["compression_N"], f, atol=1e-10*scale)
                self.assertLess(out["residual_m"], 1e-18*scale)

    def test_validation_and_touch(self):
        self.assertEqual(solve(dict(self.case, free_overlap_m=[0]*3))["compression_N"], [0]*3)
        for opts in (dict(local_N_m=[1, 2]), dict(torsion_Nm_rad=False), dict(offset_m=[]),
                     dict(free_overlap_m=[0]), dict(support_N_m=0)):
            with self.assertRaises(ValueError):
                solve(dict(self.case, **opts))
