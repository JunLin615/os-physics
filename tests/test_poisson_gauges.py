import unittest

import numpy as np

from benchmarks.poisson_gauges import case
from os_physics.identify import solve


class Poisson(unittest.TestCase):
    def test_layout_and_signed_ratio(self):
        data = case("axial")
        r = solve(**data)
        self.assertEqual(r["rank"], 5)
        self.assertEqual(r["designs"]["axial"]["rank"], 5)
        for key, multiplier in (("lateral", 1.), ("diagonal", np.sqrt(5))):
            self.assertAlmostEqual(r["designs"][key]["parameter_std"][-1],
                                   multiplier*1e-6*70e9/6e6)
        data = case("lateral", nu=-.2)
        result = solve(**data)
        self.assertEqual(result["fit_coordinates"][-1], "nu_logit")
        self.assertAlmostEqual(result["estimates"][-1], -.2)
        self.assertAlmostEqual(result["std"][-1], np.hypot(1., .2)*1e-6*70e9/6e6)

    def test_ratio_profile_and_limits(self):
        run = case()["experiments"][-1]
        run["bindings"] = {"case/materials/glass/nu": "ratio"}
        run["observations"] = run["observations"][-1:]
        data = dict(source="synthetic lateral gauge", initial=dict(ratio=0.), experiments=[run])
        result = solve(**data, profiles=dict(ratio=[-.2, 0., .25]))
        rows = result["profiles"]["ratio"]
        self.assertAlmostEqual(rows[2]["delta_chi_square"], 0.)
        self.assertAlmostEqual(rows[0]["delta_chi_square"], (.45*6e6/70e9/1e-6)**2)
        for value in (-1., .5):
            with self.assertRaisesRegex(ValueError, "profiles"):
                solve(**data, profiles=dict(ratio=[value]))
            with self.assertRaisesRegex(ValueError, "nu"):
                solve(**dict(data, initial=dict(ratio=value)))
