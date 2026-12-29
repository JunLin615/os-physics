"""Apply one coupled face flux to two fixture discretizations at identical locations."""
import argparse
import json

import numpy as np

from .fixture_cuts import quadrature, _interior_delta
from .fixture_flux import _brick, _tetra, D
from .fixture_hex import _responses
from .fixture_local import compare, stress_path
from .fixture_transfer import _source, _mechanical, basis, BATH, GAP


def study(source="Q2", plane=1, layers=1, points_m=((.01923,.00271,.00041),),
          mechanical_layers=None, mechanical_plane=None, path_m=None):
    methods = {"P1": _tetra, "Q2": _brick}
    if mechanical_layers is None:
        mechanical_layers = layers
    if mechanical_plane is None:
        mechanical_plane = plane
    sizes = plane, layers, mechanical_plane, mechanical_layers
    if source not in methods or any(type(n) is not int or n < 1 for n in sizes):
        raise ValueError("expected P1 or Q2 and positive receiver counts")
    original = (10, 2, 1)
    nodes = methods[source](original, 3)[0]
    result = dict(source=source, plane=plane, layers=layers, mechanical_layers=mechanical_layers,
                  mechanical_plane=mechanical_plane, receivers={})
    trace = {}
    delta, _, _ = _source(source, original, nodes, dict(plane=1, layers=1, gap_nm=GAP),
                          2, result, trace=trace)
    base, area, shoe, force = quadrature(trace["penetration_nm"], source, plane, 12)
    locations = np.vstack((base, shoe))
    power = np.r_[2500.*area, .4*force]*(basis(locations, original, source) @ delta+(300.-BATH))
    result.update(cut_W=float(power.sum()), cut_moment_Wm=(power @ locations).tolist())
    counts = (10*plane, 2*plane, layers)
    solid = (10*mechanical_plane, 2*mechanical_plane, mechanical_layers)
    settings = dict(plane=mechanical_plane, layers=mechanical_layers, gap_nm=GAP)
    for name, mesh in methods.items():
        row = result["receivers"][name] = {}
        try:
            xyz, K = mesh(counts, 3)[:2]
            loads = basis(locations, counts, name).T @ power
            top = np.flatnonzero(xyz[:, 2] == D)
            temp = _responses(K, top, -loads)+.1
            row.update(power_error_W=float(loads.sum()-power.sum()),
                       moment_error_Wm=(loads @ xyz-power @ locations).tolist(),
                       balance_W=float((K[top] @ temp).sum()-power.sum()))
            field = temp
            row["interior_error_K"] = 0.
            if counts != solid:
                sites = mesh(solid, 3)[0]
                field = basis(sites, counts, name) @ temp
                row["interior_error_K"] = _interior_delta(counts, solid, name, temp, field)
            motion = {}
            row["tilt_nrad"] = _mechanical(name, field, settings, 2, trace=motion)
            row["local"] = compare(points_m, name, counts, temp, solid, field, motion)
            if path_m is not None:
                row["path"] = stress_path(path_m, name, solid, field, motion)
        except (ArithmeticError, RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
            row["unresolved"] = str(exc)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", choices=["P1", "Q2"], default="Q2")
    parser.add_argument("--plane", type=int, default=1)
    parser.add_argument("--layers", type=int, default=1)
    parser.add_argument("--mechanical-layers", type=int)
    parser.add_argument("--mechanical-plane", type=int)
    parser.add_argument("--path-m", type=float, nargs=6, metavar=("X0", "Y0", "Z0", "X1", "Y1", "Z1"))
    parser.add_argument("--point-m", type=float, nargs=3, action="append", dest="points_m",
                        default=argparse.SUPPRESS)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
