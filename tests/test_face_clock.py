import unittest

import numpy as np

from os_physics import examples, solve


class FaceClock(unittest.TestCase):
    def test_ramp_and_gate(self):
        out = examples.solve("thermal-clocks")
        face = out["surface_exchange"]["x+"]
        pulse = face["absorption"]
        np.testing.assert_allclose(pulse["interval_source_J"], [80, 80])
        np.testing.assert_allclose(pulse["interval_outside_J"], [40, 40])
        np.testing.assert_allclose(pulse["interval_J"], [40, 40])
        np.testing.assert_allclose(pulse["interval_covered_moment_J_m"], [[4, 10, 20]]*2)
        np.testing.assert_allclose(pulse["interval_mapped_moment_J_m"], [[4, 20, 20]]*2)
        np.testing.assert_allclose(face["external_flux"]["interval_J"], [40, -40])
        np.testing.assert_allclose(face["interval_end_K"], [[302.8], [300.8]])
        np.testing.assert_allclose(out["history_K"], [[300], [300.8], [300.8]])

    def test_clocked_transfer_across_two_materials(self):
        case = examples.load("thermal-materials")
        del case["extra_power_W"]
        case["grid"]["faces"]["y+"] = dict(absorption=dict(
            source="Synthetic scan", frame="local", axes="xz", law="linear", times_s=[0, 2, 5],
            flux_W_m2=[[[20000], [0]], [[0], [20000]], [[0], [0]]], total_W=[2, 2, 0]))
        out = solve(case)
        for row, q, jump in zip(out["intervals"], [[1.5, .5], [.5, 1.5+5/3], [0, 4/3]],
                                out["grid"]["contacts"][0]["interval_end_jump_K"]):
            paths = row["paths"]
            np.testing.assert_allclose(paths["absorbed_J"]["y+"], q)
            self.assertAlmostEqual(row["stored_J"]+row["environment_J"], sum(q))
            self.assertAlmostEqual(paths["exported_J"][0], q[0]-paths["stored_J"][0])
            self.assertEqual(np.sign(jump), np.sign(paths["exported_J"][0]))

    def test_source_checks_before_averaging(self):
        for patch in (dict(times_s=[1, 6]), dict(times_s=[0, 4]), dict(law="hold"),
                      dict(law="invalid"), dict(total_W=[39, -39], max_abs_error_W=.1)):
            case = examples.load("thermal-clocks")
            case["grid"]["faces"]["x+"]["external_flux"].update(patch)
            with self.subTest(patch=patch), self.assertRaises(ValueError):
                solve(case)
