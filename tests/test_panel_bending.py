import unittest

import numpy as np

from benchmarks.panel_bending import compare, influence, request, run, virtual_load


class PadSlope(unittest.TestCase):
    def test_force_moment(self):
        case = run(request(2, 10000., 0.), "import_loads")["case"]
        model = virtual_load(case)
        x = np.asarray(model["nodes_m"])
        f = np.asarray(model["loads_N"])
        total = f.sum(axis=0)
        moment = np.cross(x, f).sum(axis=0)
        for edge, load in model["midpoint_loads_N"]:
            total += load
            moment += np.cross(x[edge].mean(axis=0), load)
        np.testing.assert_allclose(total, 0., atol=1e-12)
        np.testing.assert_allclose(moment, [0., 0., -1.], atol=1e-14)
        # A mirrored geometry, clamp and even temperature give zero signed slope.
        self.assertLess(abs(influence(model).sum()), 1e-17)

    def test_direct_reciprocity(self):
        for shield in (False, True):
            result = compare(2, shield, True)
            for name in ("lumped", "consistent"):
                for row in result[name].values():
                    np.testing.assert_allclose(row["direct_difference_rad"], row["difference_rad"],
                                               rtol=0, atol=1e-18)
                    self.assertLess(row["difference_rad"][-1], -1e-9)
