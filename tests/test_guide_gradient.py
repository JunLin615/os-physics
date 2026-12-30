from dataclasses import replace
import json
from pathlib import Path
import unittest

import numpy as np

from benchmarks.stop_ritz import MODEL
from os_physics import solve
from os_physics._guide_ritz import basis, responses
from os_physics._guide_stress import _strain, tensor


class GuideGradient(unittest.TestCase):
    def test_compatible_lift(self):
        m = replace(MODEL, gy=2.e-6, gz=-8.e-6, nu=.3)
        p = 3
        s = np.linspace(-1., 1., p+1)
        line = basis(s, p)[0]
        grid = tensor(line, line, line)
        x, y, z = np.meshgrid(*[(1+s)*h/2 for h in (m.length, m.width, m.width)], indexing="ij")
        free = m.gy*(y-m.width/2)+m.gz*(z-m.width/2)
        lift = np.stack([x*free, m.gy*(m.length**2-x**2)/2, -m.gz*x**2/2], axis=-1)
        coeff = np.linalg.solve(grid, lift.reshape(-1, 3)).T
        strain = _strain(s, p, coeff, m)
        np.testing.assert_allclose(strain[0], free.ravel(), atol=1.e-21)
        np.testing.assert_allclose(strain[1:], 0., atol=1.e-21)
        response, _ = responses(p, 0., m, volume=True)
        total = lift+(grid @ response[:, 0].reshape(3, -1).T).reshape(lift.shape)
        np.testing.assert_allclose(total[:, :, 0, 2], 0., atol=1.e-22)
        np.testing.assert_allclose(total[0, :, :, 0], 0., atol=1.e-22)
        np.testing.assert_allclose(total[-1, :, :, 1], 0., atol=1.e-22)
        surface = m.free_gradient(y[-1]/m.width, z[-1]/m.width)
        np.testing.assert_allclose(surface, m.nx*lift[-1, :, :, 0])

    def test_transverse_restraint(self):
        y, _ = responses(3, 0., replace(MODEL, gy=1.e-5), volume=True)
        z, _ = responses(3, 0., replace(MODEL, gz=1.e-5), volume=True)
        np.testing.assert_array_equal(y[:, 0], 0.)
        self.assertGreater(np.linalg.norm(z[:, 0]), 1.e-9)

    def test_separate_histories(self):
        data = json.loads((Path(__file__).parents[1]/"examples/stop_guide_gradient.json").read_text())
        data.update(degree=5, pixels=24, panels=24)
        self.assertLess(solve(data)["offset_m"][1][1], 0.)
        for vertex in data["vertices"]:
            del vertex["axial_strain_gradient_per_m"]
        self.assertGreater(solve(data)["offset_m"][1][0], 0.)
        data["vertices"][0]["axial_strain_gradient_per_m"] = [0.]
        with self.assertRaises(ValueError):
            solve(data)
