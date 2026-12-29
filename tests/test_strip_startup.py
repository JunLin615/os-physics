import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.exchanger import solve as run


class Startup(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"studies/wall_strip.json").read_text())
        self.case.update(cells=4, axial_reference_tolerance=None)
        self.case["startup"] = dict(initial_K=295, hot_J_K=1, cold_J_K=8, wall_J_K=42,
                                    source="synthetic", times_s=[0,1,3,7])

    def test_balance(self):
        for method in ("sparse_exponential","backward_euler"):
            self.case["startup"]["integrator"] = method
            result = run(**self.case)["startup"]
            self.assertEqual(result["thermal"],solve(result["model"]))
            np.testing.assert_allclose(result["strip_history"][0]["tip_m_rad"],0)
            for row in result["wall_intervals"]:
                self.assertLess(abs(row["imbalance_J"]),1e-10)
            self.assertGreater(result["wall_intervals"][0]["wall_change_J"],0)

    def test_steady_initial(self):
        steady = run(**dict(self.case,startup=None))
        self.case["startup"]["initial_K"] = steady["solution"]["temperature_K"]
        start = run(**self.case)["startup"]
        expected = steady["strip"]["solution"]["displacement_m_rad"][-1]
        for row in start["strip_history"]:
            np.testing.assert_allclose(row["tip_m_rad"],expected,atol=1e-12,rtol=0)

    def test_unrestrained_gradient(self):
        del self.case["wall_strip"]["anchors"]["end"]
        start = run(**self.case)["startup"]
        for row,t in zip(start["strip_history"],start["thermal"]["history_K"]):
            powers = [g*(t[i]-t[j]) for i,j,g in start["model"]["links"][:8]]
            angle = -16e-6*sum(powers)/2/(.012*14)
            self.assertAlmostEqual(row["tip_m_rad"][2],angle,places=11)

    def test_domain(self):
        self.case["startup"]["wall_J_K"] = 0
        with self.assertRaisesRegex(ValueError,"capacities"):
            run(**self.case)

    def test_layered_wall(self):
        self.case.update(axial_conduction=False)
        data = run(**dict(self.case,startup=None))
        base = data["solution"]["temperature_K"]
        cold = np.array(data["strip"]["cold_face_K"])
        hot = np.array(data["strip"]["hot_face_K"])
        layers = 4
        initial = base[:8]+np.array([cold+(hot-cold)*(j+.5)/layers for j in range(layers)]).ravel().tolist()
        self.case["startup"].update(wall_layers=layers, initial_K=initial)
        result = run(**self.case)["startup"]
        np.testing.assert_allclose(result["thermal"]["temperature_K"],initial,rtol=0,atol=1e-10)
        np.testing.assert_allclose(result["strip_history"][-1]["tip_m_rad"],
                                   data["strip"]["solution"]["displacement_m_rad"][-1],atol=1e-11)
        self.assertAlmostEqual(sum(result["model"]["capacity_J_K"][8:]),42)

    def test_layered_axial_balance(self):
        self.case["startup"].update(wall_layers=3)
        result = run(**self.case)["startup"]
        for row in result["wall_intervals"]:
            self.assertLess(abs(row["imbalance_J"]),1e-10)
        self.case["startup"]["wall_layers"] = 0
        with self.assertRaisesRegex(ValueError,"wall_layers"):
            run(**self.case)
