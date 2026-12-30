import unittest

import numpy as np

from benchmarks.fixture_return_load import restrict, study
from benchmarks.fixture_patch_pulse import redistribute
from test_fixture_front_split import run


class ReturnLoad(unittest.TestCase):
    def test_force_moments(self):
        for p in (1, 2, 3):
            q = np.zeros((3, 2*p+1, 10*p+1))
            q[0, :, 9*p:] = np.random.default_rng(9).normal(size=(2*p+1, p+1))
            load = restrict(q.ravel(), p, 2).reshape(3, 2)
            y, x = np.indices(q.shape[1:])
            self.assertAlmostEqual(q.sum(), load.sum())
            self.assertAlmostEqual((x*q).sum()/p, (load*[9, 10]).sum())
            self.assertAlmostEqual((y*q).sum()/p, (load.T*[0, 1, 2]).sum())
            q[1, 0, 10*p] = 1.
            with self.assertRaisesRegex(ValueError, "outside"):
                restrict(q.ravel(), p, 2)

    def test_cancellation(self):
        data = run("thermal_layers", 0)
        for key, row in data["rows"].items():
            n = 2 if key in ("space", "both") else 1
            q = redistribute((10, 2, n), data["transfer_J"])
            row["first_pulse_J"] = q.tolist()
            load = np.zeros_like(q)
            load[9:11] = [n, -n]
            row["history"] = [dict(step=i+1, pressure_return_J=load.tolist(), reaction_change_N=n)
                              for i in range(2*row["pulse_steps"])]
        for level in study(data)["levels"]:
            self.assertAlmostEqual(level["net_J"], 0.)
            self.assertAlmostEqual(level["absolute_sum_J"], 2*level["total_steps"])
        row["history"].pop()
        with self.assertRaisesRegex(ValueError, "incomplete"):
            study(data)
