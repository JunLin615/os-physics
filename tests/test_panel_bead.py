from pathlib import Path
import unittest

import numpy as np
from scipy.linalg import expm

from benchmarks.panel_bead import compare, request
from os_physics.project import run


class Loaded(unittest.TestCase):
    def test_single_tip_contact_and_lead(self):
        mesh = dict(text=(Path(__file__).parents[1]/"examples/coupon.msh").read_text(),
                    length_m=.001)
        sensor = dict(nodes_m=(np.eye(3)*.01).tolist(), faces=[[0, 1, 2]])
        spec = dict(capacity_J_K=.012, contact_W_m2K=1000., lead_W_K=.02)
        data = dict(frame="bench", reference=mesh, rebuilt=mesh,
                    materials=dict(glass=dict(E_Pa=1e10, nu=.2)),
                    fixed_axes=dict(clamp=[0, 1, 2]), fixed_K=dict(clamp=300),
                    conductivity_W_mK=dict(glass=10), reference_K=300, observe="loaded face",
                    panels={"loaded face": dict(flux_W_m2=[1000.]*4)},
                    pulse=dict(times_s=[0., 1., 2.], capacity_J_m3K=dict(glass=1e6),
                               power_scale={"loaded face": [1, 0]}, compare_capacity=True,
                               sensor=sensor, loaded_probe=spec))
        out = run(data, "import_loads")
        # The only free shape has face mean 1/3 and mean square 1/6.
        g = np.sqrt(3)*.05
        H = np.array([[.1/6+g/6, -g/3], [-g/3, g+.02]])
        steady = np.linalg.solve(H, [g/3, 0])
        for name, d in (("lumped", 4), ("consistent", 10)):
            transition = expm(-np.diag([6*d, 1/.012]) @ H)
            peak = steady-transition @ steady
            row = out["loaded"][name]
            np.testing.assert_allclose(np.array(row["history_K"])[1:, -2:]-300,
                                       [peak, transition @ peak], atol=1e-12, rtol=0)
            for obs in row["observation"]:
                self.assertGreater(obs["lead_J"], 0.)
                self.assertLess(abs(obs["residual_J"]), 1.e-13)

    def test_clipped_probe(self):
        row = compare(4, 10000.)["consistent"]
        self.assertGreater(row["passive_s"][0], .013)
        self.assertEqual(row["loaded_s"], [0., 0.])
        self.assertLess(row["contact_J"][1], 0.)
        self.assertLess(row["max_balance_J"], 1e-12)

    def test_invalid(self):
        for key in ("capacity_J_K", "lead_W_K", "contact_W_m2K", "unknown"):
            data = request(2, 1000., 0.)
            data["pulse"]["loaded_probe"][key] = -1.
            with self.assertRaises(ValueError):
                run(data, "import_loads")
