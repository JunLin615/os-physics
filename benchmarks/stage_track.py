"""Emit a synthetic short table motion with a moving brake footprint."""
import json
from os_physics import examples


def case():
    job = examples.load("stage_motion")
    stage = job["stages"][0]
    for pad in stage["pads"].values():
        pad["point_m"][2] = .015
        pad.update(gap_z_m=0., damping_Ns_m=[0]*3)
    track = dict(axes=dict(legacy=[1, 0]), shape=[4, 2, 2], size_m=[4e-6, 20e-6, 20e-6],
                 centre_m=[1e-6, 10e-6], sigma_m=[.3e-6, 5e-6], fraction=.8,
                 initial_K=300., capacity_J_m3K=2e6, to_stage_W_m2K=1000.,
                 conductivity_W_mK=dict(K=[290, 320], values=[.02, .03]),
                 friction_factor=dict(K=[290, 320], values=[1.5, .5]))
    motion = dict(times_s=[0., 1e-5, 2e-5], velocity_m_s=[[0.]]*3, max_step_s=2e-6,
                  thermal=dict(capacity_J_K=.001, initial_K=300., brake_tracks=dict(plate=track)),
                  brake=dict(stage="X", point_m=[0, 0, .015], static_N=1., kinetic_N=.001),
                  initial=dict(pose_m_rad=[[0, 0, -5e-7, 0, 0, 0]],
                               velocity_m_rad_s=[[.1, 0, 0, 0, 0, 0]]))
    job.update(stages=[stage], probes={}, sight=None, travel_m=[[0.]]*3, motion=motion,
               metadata=dict(source="Synthetic carriage and thermal track"))
    return job


if __name__ == "__main__":
    print(json.dumps(case()))
