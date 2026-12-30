import unittest

import numpy as np

from benchmarks.panel_bead import request
from benchmarks.panel_bead_tensor import contact, system
from benchmarks.panel_strip import thermometer
from os_physics.project import run


class Shield(unittest.TestCase):
    def test_full_shield_matches_no_bath(self):
        data = request(2, 700., .003, True)
        data["pulse"]["sensor"] = thermometer((0., 1.))
        before = run(data, "import_loads")
        data["pulse"].pop("surface_h_W_m2K")
        with self.assertRaisesRegex(ValueError, "shielding"):
            run(data, "import_loads")
        data["pulse"]["loaded_probe"]["exclude_bath"] = False
        after = run(data, "import_loads")
        for key in ("consistent", "lumped"):
            np.testing.assert_allclose(before["loaded"][key]["history_K"],
                                       after["loaded"][key]["history_K"], atol=1e-11, rtol=0)
            self.assertGreater(np.max(np.abs(np.subtract(before["continuous"][key]["history_K"],
                                                         after["continuous"][key]["history_K"]))), .001)

    def test_partial_cut(self):
        for n in (3, 10):
            _, K, _ = system(3, n, 950., 0.)
            _, S, _ = system(3, n, 950., 0., True)
            expected = np.zeros_like(K)
            expected[-2*n-2:-1, -2*n-2:-1] = .1*contact(n)[:-1, :-1]
            np.testing.assert_allclose(K-S, expected, atol=1.e-15)
            self.assertGreater(np.linalg.eigvalsh(S)[0], 0.)
