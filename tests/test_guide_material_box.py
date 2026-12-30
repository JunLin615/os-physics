import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics._guide_stress import metric


class MaterialBox(unittest.TestCase):
    def setUp(self):
        path = Path(__file__).parents[1]/"examples/stop_guide.json"
        self.case = json.loads(path.read_text())
        self.case.update(degree=3, pixels=12, panels=12)

    def test_frozen_stress(self):
        rng = np.random.default_rng(122)
        stress = rng.normal(size=(6, 12))
        for nu in (-.9, 0., .28, .49):
            np.testing.assert_allclose(metric(metric(stress, nu), nu, inverse=True), stress)
        single = solve(dict(self.case, nu=.3))
        repeated = solve(dict(self.case, nu=.3, elastic_range=dict(nu=[.3, .3], E_Pa=[7e10, 7e10])))
        for key in ("impulse_N_s", "centered_moment_N_m_s", "offset_m"):
            np.testing.assert_allclose(single[key], repeated[key], rtol=1.e-10)

    def test_uniform_material_curve(self):
        # Uniform axial displacement at zero Poisson ratio. Release at .25 s.
        out = solve(dict(self.case, vertices=[dict(load_N=0., gap_change_m=0., skew_m=0.)],
                         elastic_range=dict(E_Pa=[6.e10, 8.e10])))
        lo, hi = out["impulse_N_s"]
        for modulus in np.linspace(6.e10, 8.e10, 11):
            value = (4/3)*.25*1.5e-9*1.e-4/(2.e-13+.36*.02/modulus)
            self.assertLess(lo, value)
            self.assertGreater(hi, value)
        self.assertGreater(lo, 0.)

    def test_nested_ranges(self):
        def run(shift):
            box = dict(E_Pa=[7.e10-1.e9*shift, 7.e10+1.e9*shift], nu=[.30-.01*shift, .30+.01*shift])
            return solve(dict(self.case, nu=.3, elastic_range=box))["impulse_N_s"]
        small, large = run(1), run(2)
        self.assertLess(large[0], small[0])
        self.assertGreater(large[1], small[1])
        for bad in (dict(E_Pa=[0., 1.]), dict(typo=[1, 2]), {}, dict(nu=[.25, .5]), dict(nu=[.3, .1])):
            with self.assertRaises(ValueError):
                solve(dict(self.case, elastic_range=bad))
