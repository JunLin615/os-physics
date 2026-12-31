import unittest

import numpy as np

from os_physics import solid_pulse, stage_return
from test_stage_partners import crossed
from test_stage_memory import full
from test_pulse_area import area_case


def moving(mode="swept", period_s=1e-9):
    data = crossed()
    data["job"]["stage"]["motion"]["times_s"][-1] = period_s
    mount = data["job"]["mount"]
    mount["stops"]["search"] = mode
    mount["initial"]["source_shear_Pa"] = mount["initial"].pop("shear_tangent_Pa")
    data["scales"] = {"mount/initial/source_shear_Pa/1/1":1.}
    return data


class AreaMemory(unittest.TestCase):
    def test_linear_lift_and_restart(self):
        for mode in ("area","swept"):
            job = area_case(0,0.)
            job["stops"]["search"] = mode
            values = [[0.,2.],[0.,3.],[0.,-1.]]
            job["initial"] = dict(source_shear_Pa=values)
            first = solid_pulse.solve(**job)
            face = first["steps"][0]["stops"]
            np.testing.assert_allclose(face["source_shear_Pa"],values,atol=1e-12)
            self.assertAlmostEqual(face["source_coverage"][0],1.)
            job["segments"] *= 2
            whole = solid_pulse.solve(**job)
            del job["initial"]
            job["segments"] = job["segments"][:1]
            tail = solid_pulse.solve(**job,restart=first["restart"])
            self.assertEqual(tail["restart"],whole["restart"])

    def test_partial_integral(self):
        for shift in (.25,2.):
            job = area_case(0,0.)
            job["preload"]["displacement_m"] = [[shift,0.,0.]]*4+[[0.]*3]*4
            job["initial"] = dict(source_shear_Pa=[[0.,4.]]*3)
            face = solid_pulse.solve(**job)["steps"][0]["stops"]
            fraction = max(0.,1.-shift)**2
            self.assertAlmostEqual(face["source_coverage"][0],fraction)
            self.assertAlmostEqual(np.mean(np.array(face["source_shear_Pa"])[:,1]),4*fraction)

    def test_moving(self):
        for mode in ("area","swept"):
            row, = stage_return.solve(**moving(mode))["samples"]
            self.assertTrue(row["matched_event_history"])
            partners = [e["identity"][1] for e in row["events"]
                        if e["identity"][0].startswith("area_")]
            self.assertNotEqual(len(partners[0]), len(partners[-1]))
            self.assertIn((0,0,1), partners[-1])
            self.assertAlmostEqual(row["transition"][0][0],1.,places=5)

    def test_coordinates(self):
        data = full()
        data["job"]["mount"]["stops"]["search"] = "area"
        units = data["full_scales"]
        units["source_shear_Pa"] = units.pop("shear_tangent_Pa")
        self.assertEqual(len(stage_return._coordinates(data["job"],units)),28)
