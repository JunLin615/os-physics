"""Force and moment transfer from registered pressure and traction patches."""
import unittest

import numpy as np

from os_physics import examples
from os_physics.gmsh import import_solid
from os_physics.workflow import solve


class Dynamic(unittest.TestCase):
    def setUp(self):
        self.part = examples.load("analysis/import_solid")
        self.data = dict(mass_per_s=2., stiffness_s=2.e-8, support_groups=["clamp"],
                         stress_cells=[0])

    def run_case(self, method, **changes):
        self.part["dynamic"] = dict(self.data, **changes)
        result = solve(source="synthetic", inputs=dict(part=self.part), steps=[
            dict(name="part", analysis="import_solid", case="inputs/part"),
            dict(name="motion", analysis=method, case="steps/part/fields/dynamic")])["steps"]
        return result["part"]["fields"], result["motion"]["fields"]

    def test_dc(self):
        # Different static pressure should not enter the sweep.
        self.part["pressure_Pa"]["loaded face"] *= 2
        for method, args in (("base_sweep", dict(counts=[3])), ("sparse_sweep", dict(observe=[3]))):
            mesh, motion = self.run_case(method, drive_Hz=[0], pressure_Pa={"loaded face": 1e5}, **args)
            force = [5., -5., -5.]
            moment = np.cross([.1-1/300, .2+1/300, .3+1/300], force)
            np.testing.assert_allclose(mesh["dynamic_loads"]["resultant_real_N"], force)
            np.testing.assert_allclose(mesh["dynamic_loads"]["moment_real_Nm"], moment)
            r = motion["direct"]["support_reactions"]
            np.testing.assert_allclose(r["resultant_real_N"][0], np.negative(force))
            np.testing.assert_allclose(r["moment_real_Nm"][0], -moment)

    def test_history(self):
        for method, args in (("base_history", {}), ("sparse_history", dict(observe=[3]))):
            mesh, motion = self.run_case(method, times_s=[0, 1e-7, 2e-7],
                pressure_Pa={"loaded face": [0, 1e5, 0]},
                traction_Pa={"clamp": [[0, 0, 0], [2e4, 0, 0], [0, 0, 0]]}, **args)
            np.testing.assert_allclose(mesh["dynamic_loads"]["resultant_N"][1], [6., -5., -5.])
            self.assertEqual(motion["support_reactions"]["nodes"], [0, 1, 2])
            self.assertEqual(motion["nodal_loads"]["nodes"], [0, 1, 2, 3])
            self.assertGreater(motion["cell_stress"]["sampled_peak_Pa"][0], 0.)

    def test_quadrature(self):
        mesh, motion = self.run_case("sparse_sweep", observe=[3], drive_Hz=[100],
            traction_imag_Pa={"loaded face": [1e5, 0, 0]})
        np.testing.assert_allclose(mesh["dynamic_loads"]["resultant_imag_N"], [5*np.sqrt(3), 0, 0])
        self.assertGreater(motion["direct"]["relative_imag_m"][0][0][0], 0.)

    def test_invalid(self):
        spec = dict(self.data, times_s=[0, 1], pressure_Pa={"loaded face": [2., 0.]})
        for change in (dict(times_s=[1, 2]), dict(drive_Hz=[1]), dict(pressure_Pa={"missing": [0, 0]}),
                       dict(support_groups=["missing"]), dict(traction_Pa={"loaded face": [[0]*3]*2}),
                       dict(pressure_Pa={"loaded face": [1]}), dict(pressure_Pa={})):
            with self.assertRaises(ValueError):
                import_solid(**self.part, dynamic=dict(spec, **change))
