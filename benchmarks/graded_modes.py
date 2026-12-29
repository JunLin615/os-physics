"""Matched P2 and Q2 responses on a moving, linearly graded foundation."""
import argparse
import json

import numpy as np
from os_physics import solve
from os_physics.support_drive import quadratic_nodes
if __package__:
    from .face_drive import integrated
    from .footprint_reference import fixed_case, hex_transfer, reduce
else:
    from face_drive import integrated
    from footprint_reference import fixed_case, hex_transfer, reduce


def case(grade=.9):
    model = fixed_case(1, True)
    model.pop("springs")
    model.update(order=2, audit_modes=4, face_springs=integrated(1, [500], grade)["face_springs"])
    structure = model["structure"]
    xyz = quadratic_nodes(structure["nodes_m"], structure["tetrahedra"])
    ids = np.flatnonzero(xyz[:, 0] == 0)
    dofs = (3*ids[:, None]+np.arange(3)).ravel()
    structure["fixed"] = dofs.tolist()
    shift = (dofs % 3 == 2).astype(float)
    left, edge = model["cross_spectrum"]["inputs"]
    left["pattern"] = shift.tolist()
    edge["pattern"] = (shift*(2*xyz[dofs//3, 1]/.03-1)).tolist()
    return model


def compare(model):
    data = solve(model)
    points = np.array(model["structure"]["nodes_m"])[model["observe"]]
    hz = data["frequencies_Hz"]
    mode, q = hex_transfer(2, points, hz)
    ref, z = reduce(model, hz, q)
    p = np.array(data["transfer_real"])+1j*np.array(data["transfer_imag"])
    tet, zt = reduce(model, hz, p)
    return dict(p2_Hz=data["audit"]["natural_Hz"][0], q2_Hz=mode,
                p2_rad=tet["rms_rad"], q2_rad=ref["rms_rad"],
                modal_error_rad=data["audit"]["error_rms_rad"][0],
                max_gain_difference=abs(zt-z).max(axis=0).tolist(),
                input_W=data["input_W"], damping_W=data["damping_W"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    model = case()
    print(json.dumps(model if args.emit else compare(model), allow_nan=False))
