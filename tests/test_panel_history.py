from pathlib import Path
import unittest

import numpy as np

from benchmarks.import_loads import pulse
from os_physics._panel_history import _advance
from os_physics.project import run


class History(unittest.TestCase):
    def test_single_free_tip(self):
        mesh = dict(text=(Path(__file__).parents[1]/"examples/coupon.msh").read_text(),
                    length_m=.001)
        data = dict(frame="bench", reference=mesh, rebuilt=mesh,
                    materials=dict(glass=dict(E_Pa=1e10, nu=.2)),
                    fixed_axes=dict(clamp=[0, 1, 2]), fixed_K=dict(clamp=300),
                    conductivity_W_mK=dict(glass=10), reference_K=300, observe="loaded face",
                    panels={"loaded face": dict(flux_W_m2=[1000.]*4)},
                    pulse=dict(times_s=[0., 1., 2.], capacity_J_m3K=dict(glass=1e6),
                               power_scale={"loaded face": [1, 0]}, compare_capacity=True))
        result = run(data, "import_loads")
        # Tip K = k L / 6, power = q sqrt(3) L²/6, C = cv L³/(6 d).
        for name, d in (("lumped", 4), ("consistent", 10)):
            ref = result["continuous"][name]
            r = .1*d
            self.assertAlmostEqual(ref["rate_per_s"][0], r)
            rise = np.sqrt(3)*(1-np.exp(-r))
            self.assertAlmostEqual(ref["history_K"][1][-1], 300+rise)
            self.assertAlmostEqual(ref["interval_mean_K"][0][-1], 300+np.sqrt(3)-rise/r)
            self.assertAlmostEqual(ref["interval_mean_K"][1][-1], 300+rise*(1-np.exp(-r))/r)

    def test_separate_time_and_capacity(self):
        errors = []
        for steps in (1, 4, 16):
            out = run(pulse(steps), "import_loads")
            ref = out["continuous"]
            h = ref["lumped"]["history_K"][steps][1]
            self.assertAlmostEqual(h, 300.09610866947)
            self.assertAlmostEqual(ref["consistent"]["history_K"][steps][1], 300.28487477195)
            errors.append(abs(out["result"]["history_K"][steps][1]-h))
            self.assertEqual(len(out["result"]["snapshots"]), 2*steps+1)
        self.assertLess(errors[2], errors[1]/3)
        self.assertLess(errors[1], errors[0]/3)

    def test_bad_schedule(self):
        for bad in ({}, {"joint": None}, {"joint": [-1, 0]}):
            data = pulse(1)
            data["pulse"]["power_scale"] = bad
            with self.assertRaises(ValueError):
                run(data, "import_loads")

    def test_stationary(self):
        end, mean = _advance(np.array([0., 1e-16]), np.ones(2), np.ones(2), 2.)
        np.testing.assert_allclose(end, 3., atol=1e-14, rtol=0)
        np.testing.assert_allclose(mean, 2., atol=1e-14, rtol=0)
