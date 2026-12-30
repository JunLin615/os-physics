import unittest

import numpy as np

from benchmarks.base_axes import Elastic, _weights, real, readings


class AxisChecks(unittest.TestCase):
    def test_rectangular_grid_energy(self):
        action = Elastic(1, transverse=(2, 3))
        u = np.zeros(action.shape, dtype=real)
        # Linear x displacement with unit extension. Integral of
        # (lambda+2 mu) over 0.002 m³ is 2880 J in the bilinear form.
        u[0] = np.arange(1, 5)[:, None, None]*real(".05")
        flat = u.ravel()
        self.assertAlmostEqual(float(flat @ action.mass(action @ flat)), 2880., places=8)
        self.assertAlmostEqual(float(flat @ action.mass(flat)), 2.4*.2**2/3)
        load = action.mass(action.base[:, 0])
        self.assertAlmostEqual(float(flat @ load), 2.4*.1)
        with self.assertRaises(ValueError):
            Elastic(1, transverse=(0, 2))

    def test_mixed_quadratic(self):
        action = Elastic(2, transverse=(1, 3))
        _, w = _weights(2, {"tip": (.06, .08, .04, .07)}, set(), transverse=(1, 3))
        u = np.zeros(action.shape, dtype=real)
        u[2, -1] = np.linspace(0., .1, 3)[:, None]**2*np.linspace(0., .1, 7)
        self.assertAlmostEqual(float(w[0] @ u.ravel()), 5*(.07**2+.02**2/12)*.055)

    @unittest.skipUnless(np.finfo(real).nmant > 52, "extended precision required")
    def test_uniform_control(self):
        self.assertAlmostEqual(readings(1, 1, 1)["readings_rad"]["nominal"],
                               46.5701232281094e-6, places=15)
