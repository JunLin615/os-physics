"""Restore thermal feedback across independent meshes on the synthetic fixture."""
import argparse
import json
from math import lcm

import numpy as np
from scipy.sparse import csr_matrix, diags, vstack

from .fixture_cuts import quadrature
from .fixture_flux import L, W, D, _brick, _tetra
from .fixture_hex import _responses
from .fixture_local import stress_path, _edges, _sample
from .fixture_transfer import _mechanical, _shoe, basis, reverse_layers, BATH, GAP


def _shoe_readout(points, solid, transfer):
    """Thermal nodes to mechanical corners to bilinear z=0 shoe temperatures."""
    nx, ny, _ = solid
    scaled = points[:, :2]/[L, W]*[nx, ny]
    i, j = np.minimum(scaled.astype(int), [nx-1, ny-1]).T
    x, y = scaled.T-[i, j]
    ids = (i+(nx+1)*j)[:, None]+[0, 1, nx+1, nx+2]
    weights = np.column_stack(((1-x)*(1-y), x*(1-y), (1-x)*y, x*y))
    Q = csr_matrix((weights.ravel(), ids.ravel(), np.arange(len(ids)+1)*4),
                   shape=(len(points), transfer.shape[0]))
    return Q @ transfer


def trace_basis(counts, trace_plane):
    """P1 samples at an independent z=0 Q1 grid in x-fast order."""
    shape = (10*trace_plane, 2*trace_plane, 0)
    nx, ny, nz = counts
    if nx % shape[0] == ny % shape[1] == 0:
        # Exact coincident indices prevent tiny roundoff loads on nearby nodes.
        ids = np.arange((nx+1)*(ny+1)).reshape(ny+1, nx+1)
        ids = ids[::ny//shape[1], ::nx//shape[0]].ravel()
        return shape, csr_matrix((np.ones(len(ids)), (np.arange(len(ids)), ids)),
                                 shape=(len(ids), (nx+1)*(ny+1)*(nz+1)))
    x, y = np.meshgrid(np.linspace(0, L, shape[0]+1), np.linspace(0, W, shape[1]+1))
    sites = np.column_stack((x.ravel(), y.ravel(), np.zeros(x.size)))
    return shape, basis(sites, counts, "P1")


def shoe_projection(base, area, H, solid, nodes):
    """Project the thermal trace onto Q1 on the whole shoe, including open regions."""
    from scipy.sparse import eye

    # The common mesh splits both the P1 diagonal and Q1 cell boundaries.
    # All base nodes lie strictly inside the integration triangles.
    keep = base[:, 0] > .9*L
    Q = _shoe_readout(base[keep], solid, eye(len(nodes), format="csr"))
    Q.eliminate_zeros()
    active = np.unique(Q.indices)
    if len(active) != (solid[0]//10+1)*(solid[1]+1):
        raise ValueError("incomplete Q1 shoe support")
    Q = Q[:, active]
    test = Q.T @ diags(area[keep])
    mass = (test @ Q).toarray()
    cross = test @ H[keep]
    # Solve only on the shoe. The resulting rows can have negative coefficients.
    patch = np.linalg.solve(mass, cross.toarray())
    return csr_matrix((np.ones(len(active)), (active, np.arange(len(active)))),
                      shape=(len(nodes), len(active))) @ csr_matrix(patch)


def _cool(K, top, H, conductance, heater=0., readout=None):
    """Return delta from 300 K for a fixed pressure-dependent Robin law."""
    # H distributes heat. A distinct readout can break symmetry.
    robin = H.T @ diags(conductance) @ (H if readout is None else readout)
    return .1 + _responses(K+robin, top, heater-(300.1-BATH)*(H.T @ conductance))


def frozen_forms(K, top, H, G, conductance, nbase, xyz, shoe, watts):
    """Check mixed and adjoint returns at the same fixed pressure and Q1 flux."""
    from scipy.sparse.linalg import eigsh

    if np.any(conductance < 0):
        raise ValueError("expected nonnegative conductances")
    free = np.setdiff1d(np.arange(K.shape[0]), top)
    background = K + H[:nbase].T @ diags(conductance[:nbase]) @ H[:nbase] if nbase else K
    H, G = H[nbase:], G[nbase:]
    H.eliminate_zeros()
    G.eliminate_zeros()
    # Include the union of the supports so both spectra use the same space.
    ids = np.union1d(H.indices, G.indices)
    weighted = G.multiply(conductance[nbase:, None])
    result = dict(support=len(ids))
    for name, test in (("mixed", H), ("adjoint", G)):
        extra = test.T @ weighted
        sym = (extra + extra.T)*.5
        face = sym[ids][:, ids].toarray()
        total = (background + sym)[free][:, free]
        if len(free) <= 32:
            values, vectors = np.linalg.eigh(total.toarray())
        else:
            values, vectors = eigsh(total, k=1, which="SA",
                                     v0=np.random.default_rng(0).normal(size=len(free)))
        loads = test.T @ watts
        result[name] = dict(min_extra_W_per_K=float(np.linalg.eigvalsh(face)[0]) if len(ids) else 0.,
                            min_total_W_per_K=float(values[0]),
                            residual_W_per_K=np.linalg.norm(total @ vectors[:, 0]-values[0]*vectors[:, 0]),
                            loaded_nodes=int(np.count_nonzero(loads)),
                            negative_W=float(np.minimum(loads, 0.).sum()),
                            peak_abs_W=float(np.max(np.abs(loads))),
                            power_error_W=loads.sum()-watts.sum(),
                            moment_error_Wm=(loads @ xyz-watts @ shoe).tolist())
    return result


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
          heater_W=0., probes=None, mechanical_cooling=False, adjoint=False,
          project_shoe=False, trace_plane=None, cut_plane=1, weighted=False,
          cut_order=None, tolerance_N=1.e-11):
    sizes = plane, layers, mechanical_plane, mechanical_layers, max_steps, cut_plane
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
    if type(mechanical_cooling) is not bool or (mechanical_cooling and not trilinear):
        raise ValueError("mechanical cooling requires Q1 temperature and a boolean flag")
    if type(adjoint) is not bool or (adjoint and not mechanical_cooling):
        raise ValueError("adjoint heat return requires mechanical cooling")
    if type(project_shoe) is not bool or (project_shoe and not adjoint):
        raise ValueError("projected shoe requires adjoint return")
    if trace_plane is not None and (type(trace_plane) is not int or trace_plane < 1
                                    or not adjoint or project_shoe):
        raise ValueError("independent trace requires a positive count and unprojected adjoint")
    if type(weighted) is not bool or (weighted and trace_plane is None):
        raise ValueError("weighted contact requires an independent adjoint trace")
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
    if cut_order is not None:
        if (not trilinear or type(cut_order) is not int or cut_order < 3
                or not 0 < tolerance_N < np.inf):
            raise ValueError("expected Q1 temperature, cut order >=3 and positive force tolerance")
        result.update(cut_order=cut_order, tolerance_N=tolerance_N)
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
    trace_shape, trace_map = solid, transfer
    target_plane = lcm(plane, cut_plane)
    if trace_plane is not None:
        if not weighted:
            trace_shape, trace_map = trace_basis(counts, trace_plane)
        else:
            trace_shape = (10*trace_plane, 2*trace_plane, 0)
        result["trace_cells"] = trace_shape[:2]
        target_plane = lcm(target_plane, trace_plane)
    if cut_plane != 1:
        result["common_plane"] = lcm(target_plane, mechanical_plane)
    for step in range(max_steps):
        motion = dict(trilinear=trilinear)
        field = transfer @ temp
        try:
            tilt = _mechanical(method, field, settings, depth, trace=motion,
                               reverse_z=reverse_z, trilinear=trilinear,
                               cut_order=cut_order, tolerance_N=tolerance_N)
        except ArithmeticError as exc:
            result.update(unresolved=str(exc), failed_iteration=step+1)
            return result
        grid = _shoe(sites, motion, mechanical_plane)
        base, area, shoe, force = quadrature(grid, method, target_plane, 12)
        H = basis(np.vstack((base, shoe)), counts, method)
        conductance = np.r_[2500*area, .4*force]
        # Linear prescribed flux at z=0, integrated on the common base rule.
        heater = 0.
        if heater_W:
            heater = H[:len(base)].T @ (area*(2*heater_W/(L*W))*(base[:, 0]/L))
            result.update(heater_W=heater.sum(), heater_moment_Wm=(heater @ xyz).tolist())
        readout = H
        if mechanical_cooling:
            result["extra_temperature"] = "projected Q1" if project_shoe else "Q1"
            if trace_plane is not None:
                result["extra_temperature"] = "independent Q1"
            if project_shoe and step == 0:
                trace_map = shoe_projection(base, area, H[:len(base)], solid, sites)
            if weighted:
                from .fixture_weighted import average, diagnostics
                result["extra_temperature"] = "force-weighted Q1"
                Q, d, pressure, G = average(shoe, force, H[len(base):], trace_plane)
                conductance = np.r_[2500*area, .4*d]
            else:
                G = _shoe_readout(shoe, trace_shape, trace_map)
            readout = vstack([H[:len(base)], G], format="csr")
        distribution = readout if adjoint else H
        updated = _cool(K, top, distribution, conductance, heater, readout)
        mismatch = float(np.max(abs(updated-temp)))
        power = conductance*(readout @ temp+(300.-BATH))
        result["history"].append(dict(tilt_nrad=tilt, mismatch_K=mismatch,
                                      total_W=power.sum(), extra_W=power[len(base):].sum(),
                                      balance_W=(K[top] @ temp).sum()+np.sum(heater)-power.sum()))
        if mechanical_cooling and not weighted:
            result["history"][-1]["fixed_pressure_change_W"] = float(
                .4*force @ ((readout[len(base):]-H[len(base):]) @ temp))
        if adjoint and (mismatch <= tolerance_K or len(result["history"]) == max_steps):
            result["heat_return"] = "adjoint"
            if weighted:
                result["weighted"] = diagnostics(Q, d, pressure, G, force, H[len(base):],
                                                  temp+(300.-BATH), shoe)
            else:
                result["frozen"] = frozen_forms(K, top, H, readout, conductance,
                                                 len(base), xyz, shoe, power[len(base):])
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
    parser.add_argument("--cut-plane", type=int, default=1)
    parser.add_argument("--trace-plane", type=int)
    parser.add_argument("--weighted", action="store_true")
    parser.add_argument("--project-shoe", action="store_true")
    parser.add_argument("--adjoint", action="store_true")
    parser.add_argument("--mechanical-cooling", action="store_true")
    parser.add_argument("--trilinear", action="store_true")
    parser.add_argument("--reverse-z", action="store_true")
    parser.add_argument("--method", choices=["P1", "Q2"], default="Q2")
    for key in ("plane", "layers", "mechanical-plane", "mechanical-layers", "max-steps", "depth"):
        parser.add_argument("--"+key, type=int, default=argparse.SUPPRESS)
    parser.add_argument("--tolerance-K", type=float, default=1e-9)
    parser.add_argument("--path-m", type=float, nargs=6, default=argparse.SUPPRESS)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
