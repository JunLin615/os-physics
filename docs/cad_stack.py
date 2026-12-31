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


def simulate(step, packet, report):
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
    cycle = cad.assemble(
        frame="world", instances=parts,
        materials=dict(base=dict(E_Pa=1e9, nu=.25, alpha_per_K=1e-5),
                       cap=dict(E_Pa=2e9, nu=.25, alpha_per_K=2e-5)),
        pairs=[dict(a=["base", "top"], b=["cap", "bottom"], kn_Pa_m=1e11, kt_Pa_m=1e10,
                    preload_Pa=1e4, mu=.3, slope_W_KN=.01, background_W_m2K=100)],
        thermal=dict(conductivity_W_mK=dict(base=10, cap=20), reference_K=300,
                     times_s=[0, .1, .2], initial_K=dict(base=300, cap=300),
                     capacity_J_m3K=dict(base=2e6, cap=3e6)),
        stages=[dict(heaters=[dict(face=["cap", "top"], power_W=1)]), {}],
        observations=dict(joint=dict(face=["cap", "bottom"], datum=["base", "bottom"])))
    result = cycle["result"]
    final = result["history"][-1]["temperature_K"]
    heat = np.dot(result["capacity_J_K"], np.subtract(final, 300))
    mapped = cad.return_face(cycle, "joint", packet, index=1, instance="cap", face=4,
                             observation_id=packet["observation_id"],
                             tolerance_m=1e-9, max_angle_deg=10)
    return dict(stored_J=float(heat), peak_K=max(final), mapped=mapped)


if __name__ == "__main__":
    if len(argv) == 2:
        print(json.dumps(design(argv[1])))
    else:
        print(json.dumps(simulate("stack.step", json.loads(Path("packet.json").read_text()),
                                  json.loads(Path("report.json").read_text())), allow_nan=False))
