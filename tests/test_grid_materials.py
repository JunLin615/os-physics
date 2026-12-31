import unittest

import numpy as np

from os_physics import examples, solve


class GridMaterials(unittest.TestCase):
    def test_separate_enthalpy_and_heat_reversal(self):
        out = examples.solve("thermal-materials")
        joint, = out["grid"]["contacts"]
        materials = out["grid"]["conductivity"]["materials"]
        self.assertEqual(out["solid_storage"][materials["pad"]["storage_index"]]["nodes"], [1])
        self.assertLess(joint["jump_K"], 0)
        total = np.zeros(2)
        for index, (row, dt) in enumerate(zip(out["intervals"], np.diff(out["times_s"]))):
            p, b = np.array(out["history_K"][index+1])-300
            # Integrals of m cp with temperature measured from 300 K.
            total += row["paths"]["stored_J"]
            np.testing.assert_allclose(total, [p+.05*p*p, b-.01*b*b], atol=1e-10)
            r1, r2 = 50/(10+p), 50/(6-.4*b)
            q = (p-b)/(r1+10+r2)
            self.assertAlmostEqual(joint["interval_end_jump_K"][index], 10*q)
            np.testing.assert_allclose(joint["interval_end_face_K"][index],
                                       [300+p-q*r1, 300+b+q*r2], atol=1e-9, rtol=0)
            self.assertAlmostEqual(row["paths"]["link_J"][0], dt*q)
            self.assertAlmostEqual(row["environment_J"], dt*b/r2)
            np.testing.assert_allclose(row["paths"]["imbalance_J"], 0, atol=1e-9)

    def test_steady_disjoint_ranges(self):
        def region(ids, start, k):
            return dict(nodes=ids, k_W_mK=dict(source="Synthetic",
                        csv_text=f"T_K,k_W_mK\n{start},{k}\n{start+20},{k}"))
        grid = dict(shape=[3, 1, 1], spacing_m=[1]*3, contacts=[[1, 2, 1]],
                    materials=dict(a=region([1, 0], 325, 2), b=region([2], 295, 1)),
                    faces={"x-": dict(flux_W_m2=16), "x+": dict(temperature_K=300)})
        out = solve(dict(kind="thermal", grid=grid))
        np.testing.assert_allclose(out["temperature_K"], [344, 336, 308])
        np.testing.assert_allclose(out["grid"]["contacts"][0]["face_K"], [332, 316])

    def test_partition_and_bounds(self):
        for nodes in ([1], [0, 0], [-1], [False]):
            case = examples.load("thermal-materials")
            case["grid"]["materials"]["plate"]["nodes"] = nodes
            with self.assertRaisesRegex(ValueError, "unique"):
                solve(case)
        case = examples.load("thermal-materials")
        case["initial_K"][0] = 306
        with self.assertRaisesRegex(ValueError, "conductivity range"):
            solve(case)
        del case["grid"]["materials"]["plate"]
        with self.assertRaisesRegex(ValueError, "cover"):
            solve(case)
