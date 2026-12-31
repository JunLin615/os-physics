"""Reproduce the two-instance Mech exchange in cad.md using installed Physics."""
import json
from pathlib import Path
from sys import argv

import numpy as np

from os_physics import cad


def design(gripper):
    assembly = json.loads(Path(gripper).read_text())
    assembly["instances"] = [
        dict(id="base", part="jaw"),
        dict(id="cap", part="jaw", frame=dict(origin=[0, 0, 2], x=[1, 0, 0], z=[0, 0, 1])),
    ]
    return assembly


def simulate(step, packet, report, moving=False, sweep=False):
    parts = {}
    for row in cad.prepare(step)["solids"]:
        solid = row["solid"]
        name = solid["label"].split("/")[-2]
        fixed = {"base": "bottom", "cap": "top"}[name]
        walls = sorted(row["faces"].values(), key=lambda f: f["center_mm"][2])
        groups = dict(bottom=[walls[0]], top=[walls[-1]])
        parts[name] = dict(
            step=step, geometry=dict(groups=groups, solid=solid, size_mm=1),
            region=name, fixed_axes={fixed: [0, 1, 2]},
            binding=cad.bind(step, packet, instance=name, solid=solid, report=report))
    stages = [dict(heaters=[dict(face=["cap", "top"], power_W=1)]), {}]
    observations = dict(joint=dict(face=["cap", "bottom"], datum=["base", "bottom"]))
    if moving:
        lamp = dict(face=["base", "top"], lower_m=[-.01]*3, upper_m=[.01]*3,
                    ray_direction=[0,0,-1], irradiance_W_m2=125000)
        stages = [dict(windows=dict(lamp=lamp), moves=[
            dict(face=["cap", "top"], translation_m=[x,0,0])]) for x in (0., 1e-5)]
        if sweep:
            stages[1]["windows"]["lamp"] = dict(lamp, sweep_intervals=2)
        observations["receiver"] = dict(face=["base", "top"], datum=["base", "bottom"])
    cycle = cad.assemble(
        frame="world", instances=parts,
        materials=dict(base=dict(E_Pa=1e9, nu=.25, alpha_per_K=1e-5),
                       cap=dict(E_Pa=2e9, nu=.25, alpha_per_K=2e-5)),
        pairs=[dict(a=["base", "top"], b=["cap", "bottom"], kn_Pa_m=1e11, kt_Pa_m=1e10,
                    preload_Pa=1e4, mu=.3, slope_W_KN=.01, background_W_m2K=100)],
        thermal=dict(conductivity_W_mK=dict(base=10, cap=20), reference_K=300,
                     times_s=[0, .1, .2], initial_K=dict(base=300, cap=300),
                     capacity_J_m3K=dict(base=2e6, cap=3e6)),
        stages=stages,
        observations=observations)
    result = cycle["result"]
    final = result["history"][-1]["temperature_K"]
    heat = np.dot(result["capacity_J_K"], np.subtract(final, 300))
    if moving:
        series = cad.return_history(cycle, packet, dict(joint=dict(instance="cap", face=4),
                                    receiver=dict(instance="base", face=5)),
                                    observation_id=packet["observation_id"],
                                    tolerance_m=1e-9, max_angle_deg=10)
        return dict(stored_J=float(heat), peak_K=max(final), **series)
    mapped = cad.return_face(cycle, "joint", packet, index=1, instance="cap", face=4,
                             observation_id=packet["observation_id"],
                             tolerance_m=1e-9, max_angle_deg=10)
    return dict(stored_J=float(heat), peak_K=max(final), mapped=mapped)


if __name__ == "__main__":
    if len(argv) == 2 and argv[1] not in ("--moving", "--sweep"):
        print(json.dumps(design(argv[1])))
    else:
        print(json.dumps(simulate("stack.step", json.loads(Path("packet.json").read_text()),
                                  json.loads(Path("report.json").read_text()), moving="--moving" in argv or "--sweep" in argv,
                                  sweep="--sweep" in argv), allow_nan=False))
