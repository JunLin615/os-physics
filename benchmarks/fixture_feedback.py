"""Restore thermal feedback across independent meshes on the synthetic fixture."""
import argparse
import json

import numpy as np
from scipy.sparse import diags

from .fixture_cuts import quadrature
from .fixture_flux import D, _brick, _tetra
from .fixture_hex import _responses
from .fixture_local import stress_path
from .fixture_transfer import _mechanical, _shoe, basis, BATH, GAP


def _cool(K, top, H, conductance):
    """Return delta from 300 K for a fixed pressure-dependent Robin law."""
    robin = H.T @ diags(conductance) @ H
    return .1 + _responses(K+robin, top, -(300.1-BATH)*(H.T @ conductance))


def study(method="Q2", plane=1, layers=1, mechanical_plane=1, mechanical_layers=1,
          max_steps=16, tolerance_K=1e-9,
          path_m=(.018,.00271,.00041,.020,.00271,.00041)):
    sizes = plane, layers, mechanical_plane, mechanical_layers, max_steps
    if any(type(n) is not int or n < 1 for n in sizes) or not 0 < tolerance_K < np.inf:
        raise ValueError("expected positive counts and finite positive tolerance")
    if method not in ("Q2", "P1"):
        raise ValueError("expected P1 or Q2")
    mesh = _brick if method == "Q2" else _tetra
    counts = (10*plane, 2*plane, layers)
    solid = (10*mechanical_plane, 2*mechanical_plane, mechanical_layers)
    xyz, K = mesh(counts, 3)[:2]
    sites = mesh(solid, 3)[0]
    transfer = basis(sites, counts, method)
    top = np.flatnonzero(xyz[:, 2] == D)
    settings = dict(plane=mechanical_plane, layers=mechanical_layers, gap_nm=GAP)
    result = dict(method=method, thermal=counts, mechanical=solid, tolerance_K=tolerance_K,
                  history=[])
    # Background Robin cooling only gives a linear initial temperature.
    temp = .1 - 2500*(300.1-BATH)/(100+2500*D)*(D-xyz[:, 2])
    for _ in range(max_steps):
        motion = {}
        field = transfer @ temp
        tilt = _mechanical(method, field, settings, 2, trace=motion)
        grid = _shoe(sites, motion, mechanical_plane)
        base, area, shoe, force = quadrature(grid, method, plane, 12)
        H = basis(np.vstack((base, shoe)), counts, method)
        conductance = np.r_[2500*area, .4*force]
        updated = _cool(K, top, H, conductance)
        mismatch = float(np.max(abs(updated-temp)))
        power = conductance*(H @ temp+(300.-BATH))
        result["history"].append(dict(tilt_nrad=tilt, mismatch_K=mismatch,
                                      total_W=power.sum(), extra_W=power[len(base):].sum(),
                                      balance_W=(K[top] @ temp).sum()-power.sum()))
        if mismatch <= tolerance_K:
            result["path"] = stress_path(path_m,
                                         method, solid, field, motion)
            return result
        temp = updated
    result["unresolved"] = "thermal iteration exhausted"
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--method", choices=["P1", "Q2"], default="Q2")
    for key in ("plane", "layers", "mechanical-plane", "mechanical-layers", "max-steps"):
        parser.add_argument("--"+key, type=int, default=argparse.SUPPRESS)
    parser.add_argument("--tolerance-K", type=float, default=1e-9)
    parser.add_argument("--path-m", type=float, nargs=6, default=argparse.SUPPRESS)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
