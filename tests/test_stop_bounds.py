import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve, stop_bounds


class StopBounds(unittest.TestCase):
    def test_hidden_disk(self):
        case = json.loads((Path(__file__).parents[1]/"examples/stop_bounds.json").read_text())
        self.assertLess(max(case["penetration_m"]), 0.)
        out = solve(case)
        self.assertEqual(out["metadata"], case["metadata"])
        # p=1 µm*(.01-r²), centered at (.3,.3) on the unit reference triangle.
        for key, exact in (("active_area_m2", np.pi*1.e-6), ("compression_N", np.pi*.005),
                           ("energy_J", np.pi*1.e-10/6)):
            lo, hi = out[key]
            self.assertLess(lo, exact)
            self.assertGreater(hi, exact)
            self.assertLess(hi-lo, .01*exact)
        for side, relation in (("lower", self.assertLess), ("upper", self.assertGreater)):
            k = np.array(out["tangent_N_m"][side])
            x = np.array([0., 1., 0., .5, .5, 0.])
            relation(x @ k @ x, 1.e6*np.pi*(.3**2+.01/4))

    def test_affine_and_ties(self):
        p = np.array([0., 1., 0., .5, .5, 0.])-.25
        out = stop_bounds.solve(.5, p, 2., depth=0)
        np.testing.assert_allclose(out["active_area_m2"], .5*.75**2)
        np.testing.assert_allclose(out["compression_N"], .75**3/3)
        np.testing.assert_allclose(out["energy_J"], .75**4/12)
        for sign in (-1., 0., 1.):
            out = stop_bounds.solve(.5, sign*np.ones(6), 2.)
            np.testing.assert_allclose(out["compression_N"], max(0., sign))
            self.assertEqual("tangent_unresolved" in out, sign == 0.)

    def test_invalid(self):
        for arg in (dict(area_m2=-1.), dict(stiffness_N_m3=0.), dict(depth=-1),
                    dict(penetration_m=[1.]*5), dict(penetration_m=[np.nan]*6)):
            with self.assertRaises(ValueError):
                stop_bounds.solve(**dict(dict(area_m2=.5, penetration_m=[1.]*6,
                                              stiffness_N_m3=2.), **arg))
