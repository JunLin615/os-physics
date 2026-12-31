import unittest

from os_physics import stage_return, solid_pulse
from test_stage_memory import paired, full


def crossed():
    data = paired()
    data.update(cycles=1,event_times=True,scales={"mount/initial/shear_tangent_Pa/1/1":1.})
    mount = data["job"]["mount"]
    mount["stops"]["search"] = True
    s = mount["structure"]
    s["nodes_m"].extend([[2,0,0],[2,0,0]])
    s["tetrahedra"].extend([[1,8,2,3],[5,9,6,7]])
    s["material_ids"].extend([0,0])
    s["fixed"].extend(range(24,30))
    mount["thermal"]["initial_K"].extend([300.,300.])
    p = mount["preload"]
    p["patches"][0].update(faces=[[0,1,2],[1,8,2]],other=[[4,5,6],[5,9,6]])
    p["displacement_m"].extend([[0.]*3]*2)
    for k in ("stress_Pa","pressure_Pa","effective_gap_m","shear_Pa"):
        p[k] *= 2
    mount["initial"]["shear_tangent_Pa"] = [[0.,0.] for i in range(6)]
    mount["initial"]["velocity_m_s"] = [[0.,0.,0.] for i in range(10)]
    mount["initial"]["velocity_m_s"][1][0] = .01
    return data


class Partners(unittest.TestCase):
    def test_cross(self):
        data = crossed()
        row, = stage_return.solve(**data)["samples"]
        targets = [e["identity"][1] for e in row["events"] if e["identity"][0]=="material_target"]
        self.assertEqual(targets,[(0,0,0,0,1,0),(0,1,0,1,1,0)])
        self.assertAlmostEqual(row["transition"][0][0],1.,places=6)

    def test_different_partners(self):
        data = crossed()
        data["job"]["mount"]["initial"]["velocity_m_s"][1][0] = 0.
        data["scales"] = {"mount/initial/velocity_m_s/1/0":.01}
        row, = stage_return.solve(**data)["samples"]
        self.assertFalse(row["matched_event_history"])
        self.assertIsNone(row["transition"])

    def test_coordinates(self):
        data = full()
        data["job"]["mount"]["stops"]["search"] = True
        scales = data["full_scales"]
        scales["material_shear_Pa"] = scales.pop("shear_tangent_Pa")
        paths = stage_return._coordinates(data["job"],scales)
        self.assertEqual(len(paths),28)

    def test_restart(self):
        mount = crossed()["job"]["mount"]
        mount["initial"]["shear_tangent_Pa"][1][1] = 2.
        segments = [dict(dt_s=5e-6)]*2
        first = solid_pulse.solve(**mount,segments=segments[:1])
        whole = solid_pulse.solve(**mount,segments=segments)
        del mount["initial"]
        last = solid_pulse.solve(**mount,segments=segments[1:],restart=first["restart"])
        self.assertEqual(whole["restart"],last["restart"])
        self.assertEqual(first["steps"][0]["stops"]["target"][1],1)
