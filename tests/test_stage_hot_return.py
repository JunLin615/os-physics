import unittest
import numpy as np

from os_physics import solid_pulse, stage_return, stage_reaction
from test_stage_memory import full


def hot():
    data = full()
    mount = data["job"]["mount"]
    tie = dict(a=[[4,6,7]], b=[[1,2,3]], stiffness_N_m=900., alpha_per_K=.002,
               core_initial_K=300., capacity_J_K=2., conductance_W_K=3000.)
    mount["preload"].update(ties=[tie], shortening_m=[.005])
    mount["preload"]["patches"][0]["slope_W_KN"] = 0.
    mount["initial"] = dict(tie_core_K=[302.])
    track = dict(axes=dict(legacy=[1,0]), shape=[2,1,1], size_m=[.002,.001,.001],
                 centre_m=[.001,.0005], sigma_m=[.0002,.0002], fraction=0.,
                 initial_K=300., field_K=[[[301.]],[[299.]]], capacity_J_m3K=1e6,
                 conductivity_W_mK=1e4)
    motion = data["job"]["stage"]["motion"]
    motion.update(thermal=dict(capacity_J_K=1.,initial_K=300.,brake_tracks=dict(plate=track)),
                  brake=dict(stage="X",point_m=[0.,0.,.015],static_N=.01,kinetic_N=.001),
                  power_W=0.,max_step_s=1e-5)
    motion["initial"]["velocity_m_rad_s"][0][0] = .01
    data["full_scales"].update(tie_core_K=1., track_K=1., track_centre_m=1e-6, stored_J=1e-5)
    return data


def selected():
    data = hot()
    del data["full_scales"]
    prefix = "stage/motion/thermal/brake_tracks/plate/"
    data.update(cycles=2,scales={"mount/initial/tie_core_K/0":1.,
        prefix+"field_K/0/0/0":1., prefix+"field_K/1/0/0":1., prefix+"centre_m/0":1e-6})
    return data


class HotReturn(unittest.TestCase):
    def test_modes(self):
        # Two isolated equal cells, one face conducting 10 W/K.
        # Six bearing nodes of 1 J/K exchange with one core of 2 J/K.
        data = selected()
        data.update(cycles=1, scales=dict(list(data["scales"].items())[:2]))
        data["job"]["stage"]["motion"]["initial"]["velocity_m_rad_s"][0][0] = 0.
        data["job"]["mount"]["preload"]["ties"][0]["alpha_per_K"] = 0.
        row, = stage_return.solve(**data)["samples"]
        ratio = (1+5e-6*12000*(1/2+1/6))**-2
        decay = np.exp(-2*10/.001*1e-5)
        np.testing.assert_allclose(row["transition"],np.diag([.25+.75*ratio,.5*(1+decay)]),
                                   atol=2e-9,rtol=0)

    def test_fields(self):
        data = hot()
        job = data["job"]
        fields = stage_return._coordinates(job,data["full_scales"])
        self.assertEqual(len(fields),34)
        first = stage_reaction.coupled(**job)
        step = first["pulse"]["steps"][0]
        self.assertAlmostEqual(step["entry_stops"]["axial"]["tension_N"][0],
                               900*(.005-.002*np.sqrt(5)/3*2))
        self.assertLess(abs(step["thermal_residual_J"]),1e-11)
        end = first["intervals"][-1]["stage"]["samples"][-1]
        self.assertLess(abs(end["brake_tracks"]["plate"]["residual_J"]),1e-14)
        self.assertLess(abs(end["thermal_imbalance_J"]),1e-14)
        job["mount"]["initial"]["tie_core_K"] = [0.]
        with self.assertRaisesRegex(ValueError,"tie_core_K"):
            solid_pulse.solve(**job["mount"],segments=[dict(dt_s=1e-5)])

    def test_slack(self):
        data = selected()
        data.update(cycles=1,scales={"mount/initial/tie_core_K/0":1.})
        mount = data["job"]["mount"]
        mount["initial"]["tie_core_K"] = [300.]
        mount["preload"]["shortening_m"] = [0.]
        data["job"]["stage"]["motion"]["initial"]["velocity_m_rad_s"][0][0] = 0.
        row = stage_return.solve(**data)["samples"][0]
        self.assertFalse(row["matched_event_history"])
        self.assertIsNone(row["transition"])
