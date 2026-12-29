"""Restore thermal feedback across independent meshes on the synthetic fixture."""
import argparse
import json

import numpy as np
from scipy.sparse import diags

from .fixture_cuts import quadrature
from .fixture_flux import L, W, D, _brick, _tetra
from .fixture_hex import _responses
from .fixture_local import stress_path, _edges, _sample
from .fixture_transfer import _mechanical, _shoe, basis, reverse_layers, BATH, GAP


def _cool(K, top, H, conductance, heater=0.):
    """Return delta from 300 K for a fixed pressure-dependent Robin law."""
    robin = H.T @ diags(conductance) @ H
    return .1 + _responses(K+robin, top, heater-(300.1-BATH)*(H.T @ conductance))


def _samples(points, solid, field, motion, sign):
    trace = dict(motion, edge_map=_edges(motion))
    samples = []
    for point in points:
        try:
            row = _sample(point, solid, "P1", field, trace)
        except ValueError as exc:
            # A station on an interface may lack a unique stress.
            samples.append(dict(unresolved=str(exc)))
            continue
        row["displacement_m"] = (sign*row["displacement_m"]).tolist()
        row["stress_Pa"] = (np.outer(sign, sign)*row["stress_Pa"]).tolist()
        samples.append(row)
    return samples


def _reflected_path(path_m, solid, field, motion, probes=None):
    # Evaluate in canonical coordinates, then rotate the stress tensor
    # back to bench axes. Standard deviations and RMS are sign invariant.
    ids = reverse_layers(solid)
    sign = np.array([1., 1., -1.])
    canonical = dict(trilinear=motion.get("trilinear", False),
                     displacement_m=np.asarray(motion["displacement_m"])[ids]*sign,
                     mid_edges=ids[motion["mid_edges"]],
                     mid_displacement_m=np.asarray(motion["mid_displacement_m"])*sign)
    points = np.asarray(path_m, float).reshape(2, 3)
    row = stress_path(points*sign+[0., 0., D], "P1", solid, field[ids], canonical)
    if probes is not None:
        row["samples"] = _samples(probes*sign+[0., 0., D], solid, field[ids], canonical, sign)
    row["endpoints_m"] = points.tolist()
    for part in [row, *row["segments"]]:
        if "mean_stress_Pa" in part:
            part["mean_stress_Pa"] = (np.outer(sign, sign)*part["mean_stress_Pa"]).tolist()
    return row


def study(method="Q2", plane=1, layers=1, mechanical_plane=1, mechanical_layers=1,
          max_steps=16, tolerance_K=1e-9,
          path_m=(.018,.00271,.00041,.020,.00271,.00041), *, depth=2, reverse_z=False,
          trilinear=False, include_temperature=False, initial_delta_K=None,
          heater_W=0., probes=None):
    sizes = plane, layers, mechanical_plane, mechanical_layers, max_steps
    if any(type(n) is not int or n < 1 for n in sizes) or not 0 < tolerance_K < np.inf:
        raise ValueError("expected positive counts and finite positive tolerance")
    if method not in ("Q2", "P1"):
        raise ValueError("expected P1 or Q2")
    if type(depth) is not int or not 0 <= depth <= 5 or (method == "Q2" and depth != 2):
        raise ValueError("P2 stop depth must be 0..5, Q2 uses fixed curve integration")
    if type(reverse_z) is not bool or (reverse_z and method != "P1"):
        raise ValueError("only P2 tetrahedra support reverse_z")
    if type(trilinear) is not bool or (trilinear and method != "P1"):
        raise ValueError("only P2 tetrahedra support trilinear temperature")
    if not 0 <= heater_W < np.inf:
        raise ValueError("expected nonnegative finite heater power")
    if probes is not None and not trilinear:
        raise ValueError("probes require Q1 temperature and P2 displacement")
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
    if method == "P1":
        result.update(depth=depth, reverse_z=reverse_z)
    if trilinear:
        result["mechanical_temperature"] = "Q1"
    # Background Robin cooling only gives a linear initial temperature.
    temp = .1 - 2500*(300.1-BATH)/(100+2500*D)*(D-xyz[:, 2])
    if initial_delta_K is not None:
        seed = np.asarray(initial_delta_K, float)
        if (seed.shape != temp.shape or not np.isfinite(seed).all()
                or np.any(seed <= -300.) or np.any(abs(seed[top]-.1) > tolerance_K)):
            raise ValueError("expected a positive temperature field with top at 300.1 K")
        temp = seed.copy()
        temp[top] = .1
        result["restart"] = True
    for _ in range(max_steps):
        motion = dict(trilinear=trilinear)
        field = transfer @ temp
        tilt = _mechanical(method, field, settings, depth, trace=motion,
                           reverse_z=reverse_z, trilinear=trilinear)
        grid = _shoe(sites, motion, mechanical_plane)
        base, area, shoe, force = quadrature(grid, method, plane, 12)
        H = basis(np.vstack((base, shoe)), counts, method)
        conductance = np.r_[2500*area, .4*force]
        # Linear prescribed flux at z=0, integrated on the common base rule.
        heater = 0.
        if heater_W:
            heater = H[:len(base)].T @ (area*(2*heater_W/(L*W))*(base[:, 0]/L))
            result.update(heater_W=heater.sum(), heater_moment_Wm=(heater @ xyz).tolist())
        updated = _cool(K, top, H, conductance, heater)
        mismatch = float(np.max(abs(updated-temp)))
        power = conductance*(H @ temp+(300.-BATH))
        result["history"].append(dict(tilt_nrad=tilt, mismatch_K=mismatch,
                                      total_W=power.sum(), extra_W=power[len(base):].sum(),
                                      balance_W=(K[top] @ temp).sum()+np.sum(heater)-power.sum()))
        if mismatch <= tolerance_K:
            if include_temperature:
                result["thermal_delta_K"] = temp.tolist()
            result["path"] = (_reflected_path(path_m, solid, field, motion, probes) if reverse_z
                              else stress_path(path_m, method, solid, field, motion))
            if probes is not None:
                result["source_delta_K"] = (basis(probes, counts, method) @ temp).tolist()
                if not reverse_z:
                    result["path"]["samples"] = _samples(probes, solid, field, motion, np.ones(3))
            return result
        temp = updated
    result["unresolved"] = "thermal iteration exhausted"
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trilinear", action="store_true")
    parser.add_argument("--reverse-z", action="store_true")
    parser.add_argument("--method", choices=["P1", "Q2"], default="Q2")
    for key in ("plane", "layers", "mechanical-plane", "mechanical-layers", "max-steps", "depth"):
        parser.add_argument("--"+key, type=int, default=argparse.SUPPRESS)
    parser.add_argument("--tolerance-K", type=float, default=1e-9)
    parser.add_argument("--path-m", type=float, nargs=6, default=argparse.SUPPRESS)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
