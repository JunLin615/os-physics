import unittest

import numpy as np

from os_physics import examples, solve


class GridAxial(unittest.TestCase):
    def test_corner_heating(self):
        out = examples.solve("thermal-orthotropic")
        t = out["temperature_K"]
        self.assertGreater(t[5], t[6])
        self.assertAlmostEqual(sum(out["environment_W"]), .4)
        self.assertAlmostEqual(out["surface_exchange"]["z+"]["temperature_K"][0],
                               t[4]+.4*50/(5+.1*(t[4]-300)))

        def k(i, stride):
            if i < 4:
                return 20
            return {1: 100, 2: 50, 4: 5}[stride]*(1+.02*(t[i]-300))

        for (i, j), q in zip(out["link_nodes"], out["link_W"]):
            delta = j-i
            resistance = 50/k(i, delta)+50/k(j, delta)+(10 if delta == 4 else 0)
            self.assertAlmostEqual(t[i]-t[j], q*resistance)
        for joint in out["grid"]["contacts"]:
            i, j = joint["nodes"]
            a, b = joint["face_K"]
            self.assertAlmostEqual(b-t[j], joint["flow_W"]*50/k(j, 4))
            self.assertAlmostEqual(a-b, joint["flow_W"]*10)

    def test_all_normals_and_interval_jumps(self):
        spec = dict(source="Synthetic", csv_text="T_K,kx_W_mK,ky_W_mK,kz_W_mK\n290,2,4,8\n320,2,4,8")
        for axis, key in enumerate("xyz"):
            shape = [1, 1, 1]
            shape[axis] = 2
            grid = dict(shape=shape, spacing_m=[1]*3, k_W_mK=spec,
                        faces={key+"+": dict(temperature_K=300)}, contacts=[[0, 1, .25]])
            case = dict(kind="thermal", grid=grid, power_W=[2, 0], times_s=[0, 1, 2],
                        initial_K=[300, 300], capacity_J_K=[1, 1])
            out = solve(case)
            joint, = out["grid"]["contacts"]
            k = 2**(axis+1)
            self.assertEqual(out["grid"]["conductivity"]["final_axial_W_mK"][key], [k, k])
            for (a, b), (left, right), row in zip(out["history_K"][1:],
                                                    joint["interval_end_face_K"], out["intervals"]):
                self.assertAlmostEqual((a-left)*2*k, (left-right)*4)
                self.assertAlmostEqual((right-b)*2*k, (left-right)*4)
                self.assertAlmostEqual(row["environment_J"], (b-300)*2*k)

    def test_incomplete_axes_rejected(self):
        case = examples.load("thermal-orthotropic")
        table = case["grid"]["materials"]["spreader"]["k_W_mK"]
        table["csv_text"] = "T_K,kx_W_mK,ky_W_mK\n290,2,4\n320,2,4"
        with self.assertRaisesRegex(ValueError, "kz_W_mK"):
            solve(case)
