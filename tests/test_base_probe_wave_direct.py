import unittest

import numpy as np

from benchmarks.base_probe_wave_direct import direct, study
from benchmarks.base_probe_wave_drag import EDGES


class Direct(unittest.TestCase):
    def test_energy_control_and_modal_comparison(self):
        low = study(6, order=6)
        self.assertGreater(low["modal_difference_max_m"], 1.e-16)
        self.assertLess(low["modal_difference_max_m"], low["truncation_max_m"])
        high = study(6, order=14)
        self.assertLess(high["truncation_max_m"], 1.e-23)
        self.assertLess(high["modal_difference_max_m"], 1.e-16)

    def test_delayed_start_keeps_state_and_gate_integral(self):
        full, _, _ = direct(4)
        late, _, _ = direct(4, edges=EDGES[[1, 3, 6]])
        for i, (a, b) in enumerate(((1, 3), (3, 6))):
            expected = np.average(full[:, a:b], axis=1, weights=np.diff(EDGES)[a:b])
            np.testing.assert_allclose(late[:, i], expected, atol=1.e-19, rtol=0.)

    def test_invalid(self):
        for kwargs in (dict(order=1), dict(step_us=np.inf), dict(edges=[0., .004]),
                       dict(edges=[0., 0.]), dict(edges=[-.001, 0.])):
            with self.assertRaises(ValueError):
                direct(**kwargs)
