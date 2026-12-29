import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class FibreTests(unittest.TestCase):
    def setUp(self):
        path = Path(__file__).resolve().parents[1] / "examples/frame_fibres.json"
        self.case = json.loads(path.read_text())
        self.element = self.case["elements"][0]

    def section(self):
        return solve(self.case)["sections"][0]

    def test_simple_supports(self):
        sec = self.section()
        np.testing.assert_allclose(sec["x_m"], [0, .25, .5, .75, 1])
        x = np.array(sec["x_m"])
        np.testing.assert_allclose(sec["bending_Nm"], 7.8*x*(1-x)/2, atol=1e-14)
        np.testing.assert_allclose(sec["normal_Pa"][2], [5.85e6, -5.85e6])
        self.assertAlmostEqual(sec["max_Pa"], 5.85e6)

    def test_cantilever(self):
        self.case.update(fixed=[0, 1, 2], gravity_m_s2=[0, 0],
                         loads=[[0, 0, 0], [100, -1, 0]])
        sec = self.section()
        np.testing.assert_allclose(sec["normal_Pa"][0], [-5e6, 7e6])
        np.testing.assert_allclose(sec["normal_Pa"][-1], [1e6, 1e6])

    def test_axial_gravity(self):
        self.case.update(nodes_m=[[0, 1], [0, 0]], fixed=[0, 1, 2])
        sec = self.section()
        np.testing.assert_allclose(sec["normal_Pa"][0], [78000, 78000])
        np.testing.assert_allclose(sec["normal_Pa"][-1], 0, atol=1e-10)

    def test_thermal_and_prestrain(self):
        self.case.update(fixed=list(range(6)), gravity_m_s2=[0, 0])
        self.element.update(alpha_per_K=1e-5, gradient_K_m=200, pretension_N=100)
        np.testing.assert_allclose(self.section()["normal_Pa"][0], [3e6, -1e6])
        self.case.update(fixed=[0, 1, 2])
        np.testing.assert_allclose(self.section()["normal_Pa"], 0, atol=1e-7)

    def test_bad_stations(self):
        for bad in (dict(stations=[1.1]), dict(stations=1), dict(fibre_y_m=[1, 2])):
            with self.assertRaises(ValueError):
                solve(dict(self.case, elements=[dict(self.element, **bad)]))
