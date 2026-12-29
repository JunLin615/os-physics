import unittest

import numpy as np

from benchmarks.softening import case, reference
from os_physics import solve


class Softening(unittest.TestCase):
    def test_nonuniform_rail(self):
        field = solve(case())["structure"]
        cut = field["force_sections"]["mid"]
        for prefix in ("", "nodal_"):
            self.assertAlmostEqual(cut[prefix+"force_N"][1], reference(0))
            self.assertAlmostEqual(cut[prefix+"moment_Nm"][2], reference(1))
        self.assertLess(field["traction_jumps"]["rms_Pa"], 1e-5)

    def test_cubic_stress_on_shared_triangle(self):
        # Fully restrained upper cell has sigma_zz = -100 x²(1+0.5x), lower has zero.
        material = dict(E_Pa=1e6, nu=0., alpha_per_K=0.,
                        alpha_law=dict(slope_per_K2=2e-6, range_delta_K=[0, 10]),
                        stiffness_law=dict(slope_per_K=.05, range_delta_K=[0, 10]))
        model = dict(kind="solid", frame="bench", fixed=list(range(15)),
                     nodes_m=[[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, -1]],
                     materials=[material, dict(E_Pa=1e6, nu=0.)], material_ids=[0, 1],
                     delta_K=[0, 10, 0, 0, 0], tetrahedra=[[0, 1, 2, 3], [0, 1, 2, 4]],
                     traction_jump_count=1)
        for order in (1, 2):
            r = solve(dict(model, order=order))
            self.assertAlmostEqual(r["stress_Pa"][0][2], -100*.25**2*1.125)
            expected = 2e4*(1/30+1/42+.25/56)
            self.assertAlmostEqual(r["traction_jumps"]["rms_Pa"]**2, expected)
            if order == 2:
                coords = np.asarray(model["nodes_m"])
                mids = coords[r["mid_edges"]].mean(axis=1)
                work = np.array(r["mid_reaction_N"])[:, 2] @ (mids[:, 0]*mids[:, 2])
                # Virtual displacement uz=xz, integrate x sigma_zz over the upper tetrahedron.
                self.assertAlmostEqual(work, -100*(1/120+.5/210))

    def test_uniform_isotropic_pressure_and_ranges(self):
        from benchmarks.expansion_fit import case as coupon
        m = coupon()["experiments"][1]["model"]
        mat = m["structure"]["materials"][0]
        m["fixed_K"] = {str(i): 310. for i in range(8)}
        mat["stiffness_law"] = dict(slope_per_K=-.02, range_delta_K=[0., 20.])
        for order in (1, 2):
            m["structure"]["order"] = order
            u = solve(m)["structure"]["displacement_m"][4][2]
            self.assertAlmostEqual(u*1e9, -.01*1e6/(65*.8))
        for slope, limit in ((-.05, 20.), (-.02, 9.), (True, 20.)):
            mat["stiffness_law"].update(slope_per_K=slope, range_delta_K=[0., limit])
            with self.assertRaisesRegex(ValueError, "stiffness_law"):
                solve(m)

    def test_rotated_stiffness_at_reference_and_at_temperature(self):
        import json
        from pathlib import Path
        model = json.loads((Path(__file__).parents[1]/"examples/elastic_axes.json").read_text())
        model["delta_K"] = [10.]*len(model["nodes_m"])
        base = solve(model)
        for mat in model["materials"]:
            mat["stiffness_law"] = dict(slope_per_K=-.02, range_delta_K=[0., 10.])
        loaded = solve(model)
        np.testing.assert_allclose(loaded["stress_Pa"], np.array(base["stress_Pa"])*.8, atol=1e-7)
