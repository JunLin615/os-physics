import unittest

import numpy as np

from os_physics import examples, solve


class GridConductivity(unittest.TestCase):
    def test_discrete_slab(self):
        out = solve(examples.load("thermal-conductivity"))
        # 8 W through a cold half-cell requires rise*(1+rise/10)=4.
        rise = np.sqrt(65)-5
        np.testing.assert_allclose(out["temperature_K"], [306+2*rise, 300+rise])
        np.testing.assert_allclose(out["grid"]["contacts"][0]["face_K"], [304+2*rise, 300+2*rise])
        self.assertAlmostEqual(out["surface_exchange"]["x+"]["fixed_face_W"][0], 8)
        np.testing.assert_allclose(out["grid"]["conductivity"]["final_k_W_mK"], [2, 1+rise/10])

    def test_joint_history_with_heat_capacity_table(self):
        case = examples.load("thermal-logs")
        case["grid"]["k_W_mK"] = examples.load("thermal-conductivity")["grid"]["k_W_mK"]
        case["grid"]["faces"] = {"x+": dict(temperature_K=[300, 301, 302])}
        out = solve(case)
        contact, = out["grid"]["contacts"]
        for row, t, (a, b), q in zip(out["intervals"], out["history_K"][1:],
                                      contact["interval_end_face_K"], contact["interval_end_W"]):
            self.assertAlmostEqual(a-b, 10*q)
            self.assertAlmostEqual((t[0]-a)*(1+(t[0]-300)/10), 50*q)
            self.assertAlmostEqual(row["environment_J"], row["paths"]["fixed_face_J"]["x+"][0])
            self.assertAlmostEqual(row["imbalance_J"], 0)

    def test_map_and_film(self):
        case = examples.load("thermal-flux")
        face = case["grid"]["faces"]["x+"]
        face.update(h_W_m2K=5, ambient_K=300)
        case["grid"]["k_W_mK"] = examples.load("thermal-conductivity")["grid"]["k_W_mK"]
        out = solve(case)
        cell = out["history_K"][1][0]
        surface = out["surface_exchange"]["x+"]["interval_end_K"][0][0]
        self.assertAlmostEqual((surface-cell)*20*(1+(cell-300)/10), 60-5*(surface-300))

    def test_range(self):
        case = examples.load("thermal-conductivity")
        case["grid"]["faces"]["x-"]["flux_W_m2"] = 10000
        with self.assertRaisesRegex(ValueError, "conductivity range"):
            solve(case)
        case["grid"]["k_W_mK"]["csv_text"] = "T_K,k_W_mK\n290,1\n300,-1"
        with self.assertRaisesRegex(ValueError, "positive grid conductivity"):
            solve(case)
