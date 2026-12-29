import json
import unittest
import numpy as np

from benchmarks.thermometer_pulse import SAVED, continuum, ON, BATH, compare


class Pulse(unittest.TestCase):
    def setUp(self):
        self.packet = json.loads(SAVED.read_text().splitlines()[0])

    def test_series(self):
        times = [0, ON, 2*ON, 100*ON]
        ref = continuum(self.packet, times)
        np.testing.assert_allclose(ref, continuum(self.packet, times, 8192), rtol=0, atol=1e-9)
        np.testing.assert_allclose(ref[[0, -1]], BATH, rtol=0, atol=1e-10)
        self.assertGreater(ref[1], ref[2])
        # At short times the insulated top follows the uniform adiabatic rise.
        self.packet["result"]["volume"]["density_W_m3"] = [1e15]*2
        value = continuum(self.packet, [.01*ON])[0]
        self.assertAlmostEqual(value-BATH, 1e15*.01*ON/2e6, places=8)

    def test_separation(self):
        coarse, fine = [compare(self.packet, 3, n) for n in (8, 32)]
        np.testing.assert_allclose(coarse["mesh_K"], fine["mesh_K"], atol=1e-11)
        self.assertAlmostEqual(fine["estimate_W_mK"], coarse["estimate_W_mK"])
        self.assertLess(abs(fine["time_K"][0]), .3*abs(coarse["time_K"][0]))
        np.testing.assert_allclose(np.sum([fine[k] for k in ("mesh_K", "time_K", "fit_K")], axis=0),
                                   fine["total_K"], rtol=0, atol=1e-12)
        self.assertLess(fine["max_imbalance_J"], 1e-27)
