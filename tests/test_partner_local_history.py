import json
from pathlib import Path
import unittest

import numpy as np

from benchmarks.shoe_partner_local_history import contribution, study


class LocalHistory(unittest.TestCase):
    def test_oblique_response(self):
        rng = np.random.default_rng(57)
        z = -np.geomspace(.01, 300., 8)
        U = rng.normal(size=(8, 8))
        probe = rng.normal(size=(3, 8))
        shape = np.array([0, .1, .2, .7])
        centre = np.array([.25, .5, .25])
        width = np.array([.2, .2, .2])
        piece = dict(work_range_J_m2=[.01, .1], fraction=[.05, 1.], nodes=[0,1,2],
                     centre=centre, radius=width)
        low, high = contribution((z, U, probe), shape, piece).T
        for i in range(3):
            for sign in (-1, 1):
                bary = centre+sign*np.roll([.2, 0., -.2], i)
                initial = .5*(shape @ U[:4]+bary @ U[4:7])
                t = np.linspace(0., .95, 1025)
                for mass in (.01, .1):
                    sample = mass*(initial*np.exp(t[:, None]*z)) @ probe.T
                    self.assertTrue(np.all((low <= sample) & (sample <= high)))

    def test_energy_and_storage(self):
        source = Path(__file__).parents[1]/"benchmarks/data/shoe_partner_reset.json"
        rows = json.loads(source.read_text())["corrected"]
        r = study(rows, depth=2, order=1, divisions=2)
        self.assertGreater(r["strokes"], 0)
        for leg in r["history"]:
            self.assertGreater(leg["work_J"][0], 0)
            np.testing.assert_allclose(leg["storage_J"], leg["cumulative_J"], atol=1e-14, rtol=0.)
