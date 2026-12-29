"""Replay signed heat and traction after reversing a synthetic pad diagonal."""
import argparse
import json
from pathlib import Path

import numpy as np

from os_physics.gmsh import read, compare_patch


def case(shift_m=0.):
    text = (Path(__file__).parents[1]/"examples/pad.msh").read_text()
    original = read(text, "bench", .001)
    rebuilt = read(text, "bench", .001, placement=dict(
        local_frame="pad", axes=[[1, 0, 0], [0, 0, 1], [0, -1, 0]],
        origin_m=[0, .01+shift_m, 0]))
    y = np.asarray(original["nodes_m"])[:, 1]
    audit = compare_patch(original, rebuilt, "joint", flux_W_m2=2e6*(y-.005),
                          traction_Pa=np.outer(y, [2e7, 0, 0]))
    x = np.array(rebuilt["nodes_m"])
    positions = {tag: i for i, tag in enumerate(rebuilt["node_tags"])}
    indices = [positions[tag] for tag in audit["rebuilt_node_tags"]]
    force = np.zeros_like(x)
    power = np.zeros(len(x))
    force[indices] = audit["rebuilt_loads_N"]
    power[indices] = audit["rebuilt_power_W"]
    mount = rebuilt["node_sets"]["mount"]
    structure = dict(nodes_m=x.tolist(), tetrahedra=rebuilt["tetrahedra"],
                     frame="bench", loads_N=force.tolist(),
                     fixed=[3*i+j for i in mount for j in range(3)],
                     material_ids=[0]*len(rebuilt["tetrahedra"]),
                     materials=[dict(E_Pa=7e10, nu=.22, alpha_per_K=8e-6)])
    patch = dict(faces=rebuilt["faces"]["joint"], source="synthetic clipped dipole",
                 nodal_power_W=power.tolist())
    return dict(kind="assembly", structure=structure, absorption=None, triangles=[],
                fixed_K={str(i): 300 for i in mount}, reference_K=300,
                conductivity_W_mK=[10], observe=rebuilt["node_sets"]["joint"],
                additional_sources=dict(ramp=dict(integrated_surface=patch)),
                metadata=dict(shift_m=shift_m, coverage=audit))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shift-m", type=float, default=0.)
    print(json.dumps(case(parser.parse_args().shift_m), allow_nan=False))
