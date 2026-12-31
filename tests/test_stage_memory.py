import unittest
import numpy as np

from os_physics import stage_return, solid_pulse
from test_stage_reaction import job
from test_pulse_faces import blocks


def paired():
    case = job(1)
    motion = case["stage"]["motion"]
    del motion["servos"]
    motion["initial"]["velocity_m_rad_s"] = [[0]*6]
    motion["times_s"][-1] = 1e-5
    mount = blocks(0,0.)
    del mount["segments"]
    mount["structure"]["frame"] = "bench"
    mount.update(stops=dict(preload_faces=True),initial=dict(shear_tangent_Pa=[[0.,0.] for _ in range(3)]))
    case["mount"] = mount
    return dict(job=case,cycles=2,epsilon=.01,scales={"mount/initial/shear_tangent_Pa/0/1":1.})


def full():
    case = paired()
    del case["scales"]
    del case["job"]["mount"]["initial"]
    case.update(cycles=1, full_scales=dict(pose_m_rad=1e-9,velocity_m_rad_s=1e-4,
                     relative_m=1e-6,velocity_m_s=1e-3,temperature_K=1.,shear_tangent_Pa=1.))
    return case


class Memory(unittest.TestCase):
    def test_stick(self):
        case = paired()
        out = stage_return.solve(**case)
        for row in out["samples"]:
            self.assertEqual(row["transition"],[[1.]])
        case["job"]["mount"]["initial"]["shear_tangent_Pa"][0][1] = 12.
        row = stage_return.solve(**case)["samples"][-1]
        self.assertIsNone(row["transition"])
        self.assertAlmostEqual(row["forward"][0][0],0.)
        self.assertAlmostEqual(row["backward"][0][0],1.)

    def test_frame(self):
        n = np.array([[1.,2.,3.]])/np.sqrt(14)
        axes = solid_pulse.shear_basis(n)[0]
        np.testing.assert_allclose(axes@axes.T,np.eye(2),atol=1e-15)
        np.testing.assert_allclose(np.cross(*axes),n[0])
        with self.assertRaisesRegex(ValueError,"unit"):
            solid_pulse.shear_basis(2*n)

    def test_state(self):
        # Sticking spring, one free node, k_bulk=1000, kt area=1000 N/m.
        data = blocks(0,0.)
        data["initial"] = dict(shear_tangent_Pa=[[0,0],[6,0],[0,0]])
        row = solid_pulse.solve(**data)["steps"][0]
        h = .04
        # Endpoint shear, midpoint bulk, force 6/6=1 N.
        x = h*h/(2+h*h*(500+1000))
        self.assertAlmostEqual(row["relative_m"][1][0],x)
        self.assertAlmostEqual(row["stops"]["shear_Pa"][1][0],6-6000*x)
        self.assertLess(abs(row["mechanical_residual_J"]),1e-14)

    def test_fields(self):
        data = full()
        scales = stage_return._coordinates(data["job"],data["full_scales"])
        self.assertEqual(len(scales),28)
        self.assertEqual(sum("shear_tangent" in key for key in scales),6)
        data["job"]["mount"]["stops"]["search"] = True
        with self.assertRaisesRegex(ValueError,"face memory"):
            stage_return._coordinates(data["job"],data["full_scales"])
