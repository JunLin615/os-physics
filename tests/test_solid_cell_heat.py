import unittest

import numpy as np

from os_physics import mesh, solve, thermal_overlap


class SolidCellHeat(unittest.TestCase):
    def setUp(self):
        box = dict(size_m=[.02, .01, .01], frame="bench")
        self.source = mesh.solve([2, 1, 1], **box, axis_fractions={"x": [0., .2, 1.]})
        target = self.target = mesh.solve([1, 1, 1], **box)
        self.case = {k: target[k] for k in ("nodes_m", "tetrahedra", "frame")}
        self.case.update(kind="solid", fixed=[3*i+j for i in target["node_sets"]["x-"] for j in range(3)],
                         material_ids=[0]*6, materials=[dict(E_Pa=70e9, nu=.25, alpha_per_K=1e-5)])

    def test_affine(self):
        field = lambda g: np.array(g["nodes_m"]) @ [300., 500., -120.]
        r = thermal_overlap.solve(self.source, self.target, field(self.source), 1e6)
        direct = solve(dict(self.case, cell_mean_K=r["cell_mean_K"]))
        old = solve(dict(self.case, delta_K=field(self.target).tolist()))
        self.assertEqual(direct["stress_location"], "cell_average")
        for key, tol in (("displacement_m", 1e-18), ("reaction_N", 1e-11), ("stress_Pa", 1e-6)):
            np.testing.assert_allclose(direct[key], old[key], atol=tol, rtol=0.)

    def test_constrained_temperature_kink(self):
        # The volume mean of max(x/L - .2, 0) is .32, its value at
        # the centroid of a tetrahedron need not equal the cell mean.
        T = np.maximum(np.array(self.source["nodes_m"])[:, 0]/.02-.2, 0.)
        r = thermal_overlap.solve(self.source, self.target, T, 1e6)
        result = solve(dict(self.case, cell_mean_K=r["cell_mean_K"], fixed=list(range(24))))
        stress = np.array(result["stress_Pa"])
        np.testing.assert_allclose(stress[:, :3].mean(axis=0), -70e9*1e-5*.32/.5)
        np.testing.assert_allclose(stress[:, 3:], 0.)
        self.assertGreater(np.ptp(stress[:, 0]), 1e5)

    def test_incompatible_inputs(self):
        case = dict(self.case, cell_mean_K=[1.]*6)
        for options in (dict(delta_K=[0.]*8), dict(order=2), dict(cell_mean_K=[0.]*5),
                        dict(cell_mean_K=[np.inf]*6), dict(energy_audit=True),
                        dict(traction_jump_count=1), dict(strain_gauges=[]), dict(force_sections=[]),
                        dict(materials=[dict(case["materials"][0],
                                             alpha_law=dict(slope_per_K2=1e-8, range_delta_K=[0., 10.]))])):
            with self.assertRaises(ValueError):
                solve(dict(case, **options))
