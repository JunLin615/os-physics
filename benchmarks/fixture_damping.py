"""Fit bulk-only Rayleigh loss projections on the synthetic loaded fixture."""
import argparse
import json

import numpy as np
from scipy.linalg import eigvals
from scipy.sparse.linalg import eigsh

from .fixture_live import study, transient
from .fixture_transfer import GAP, SIZE, _mechanical, basis, mesh


def projected(omega, bulk, modes, ratios):
    """Use mass-normalized modes of the total tangent, with one-based indices."""
    omega, bulk, target = (np.asarray(x, float) for x in (omega, bulk, ratios))
    count = len(omega)
    if (omega.ndim != 1 or not np.isfinite(omega).all() or np.any(omega <= 0.)
            or bulk.shape != (count, count) or not np.isfinite(bulk).all()
            or target.shape != (2,) or not np.isfinite(target).all() or min(target) < 0.
            or len(modes) != 2 or any(type(i) is not int or not 1 <= i <= count for i in modes)
            or modes[0] == modes[1]):
        raise ValueError("expected positive frequencies, projected bulk, distinct modes and two losses")
    if not np.allclose(bulk, bulk.T, rtol=1.e-8, atol=1.e-9*np.max(abs(bulk))):
        raise ValueError("expected symmetric projected stiffness")
    bulk = .5*(bulk+bulk.T)
    ids = np.asarray(modes)-1
    diagonal = np.diag(bulk)
    out = dict(frequency_Hz=(omega/(2*np.pi)).tolist(), modes=list(modes), ratios=target.tolist(),
               bulk_fraction=(diagonal/omega**2).tolist())
    # Balance the columns before estimating conditioning. Coefficients
    # from total omega² would incorrectly damp the fixture springs.
    scale = max(abs(diagonal[ids]))
    if scale == 0.:
        return dict(out, unresolved="no bulk strain in calibration modes")
    matrix = np.column_stack((np.ones(2), diagonal[ids]/scale))
    if np.linalg.matrix_rank(matrix) < 2:
        return dict(out, unresolved="dependent loss projections")
    alpha, beta_scaled = np.linalg.solve(matrix, 2*omega[ids]*target)
    beta = beta_scaled/scale
    out.update(alpha_per_s=alpha, beta_s=beta, scaled_condition=np.linalg.cond(matrix))
    if min(alpha, beta) < 0:
        return dict(out, unresolved="negative damping parameter required")
    drag = alpha*np.eye(count)+beta*bulk
    # Dimensionless modal coupling and poles of the retained block.
    normalized = drag/(2*np.sqrt(np.outer(omega, omega)))
    poles = eigvals(np.block([[np.zeros_like(bulk), np.diag(omega)],
                              [-np.diag(omega), -drag]]))
    out.update(projected_ratio=np.diag(normalized).tolist(),
               max_offdiagonal=float(np.max(abs(normalized-np.diag(np.diag(normalized))))),
               reduced_poles_per_s=sorted([[r.real, r.imag] for r in poles]))
    return out


def fit(run, modes, ratios, count=6, density=2700., *, shapes=None):
    if "unresolved" in run:
        return dict(unresolved=run["unresolved"])
    if (not 0 < density < np.inf or type(count) is not int or count < 2
            or run["method"] != "P1" or run["mechanical_temperature"] != "Q1"):
        raise ValueError("expected P1/Q1 fixture, positive density and at least two modes")
    solid = run["mechanical"]
    xyz = mesh(solid, SIZE, "bench")["nodes_m"]
    field = basis(xyz, run["thermal"], "P1") @ run["thermal_delta_K"]
    settings = dict(plane=solid[0]//10, layers=solid[2], gap_nm=GAP)
    state = {}
    trace = {} if shapes is not None else None
    tilt = _mechanical("P1", field, settings, run["depth"], reverse_z=run["reverse_z"],
                       trilinear=True, trace=trace, linearization=state, cut_order=run.get("cut_order"),
                       tolerance_N=run.get("tolerance_N", 1.e-11))
    free = state["free"]
    if count >= len(free):
        raise ValueError("mode count must be less than the number of free DOFs")
    K = state["stiffness"][free][:, free]
    M = density*state["volume"][free][:, free]
    bulk = state["bulk"][free][:, free]
    w2, phi = eigsh(K, M=M, k=count, sigma=0., which="LM",
                    v0=np.random.default_rng(0).normal(size=len(free)))
    if min(w2) <= 0.:
        return dict(unresolved="nonpositive tangent frequency", omega_squared=w2.tolist())
    result = projected(np.sqrt(w2), phi.T @ (bulk @ phi), modes, ratios)
    if shapes is not None:
        vectors = np.zeros((len(state["initial"]), count))
        vectors[free] = phi
        shapes.update(counts=solid, reverse_z=run["reverse_z"], nodes=xyz,
                      edges=trace["mid_edges"], vectors=vectors, density=density,
                      mass=density*state["volume"], omega=np.sqrt(w2),
                      free=free, tangent_free=K, bulk_free=bulk, mass_free=M,
                      bulk_modal=phi.T @ (bulk @ phi))
    force = M @ phi*w2
    residual = np.linalg.norm(K @ phi-force, axis=0)/np.linalg.norm(force, axis=0)
    result.update(relative_modal_residual=residual.tolist(), initial_nrad=tilt,
                  mass_orthogonality_error=float(np.max(abs(phi.T @ (M @ phi)-np.eye(count)))))
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--counts", type=int, nargs=4, default=(1, 1, 1, 1))
    p.add_argument("--count", type=int, default=6)
    p.add_argument("--modes", type=int, nargs=2, required=True)
    p.add_argument("--ratios", type=float, nargs=2, required=True)
    p.add_argument("--density", type=float, default=2700.)
    p.add_argument("--reverse-z", action="store_true")
    p.add_argument("--steps", type=int, nargs="+", default=[])
    args = p.parse_args()
    run = study("P1", *args.counts, trilinear=True, include_temperature=True,
                heater_W=1.e-5, reverse_z=args.reverse_z, cut_order=12)
    result = fit(run, args.modes, args.ratios, args.count, args.density)
    result.update(counts=args.counts, density_kg_m3=args.density, reverse_z=args.reverse_z)
    print(json.dumps(result, allow_nan=False), flush=True)
    if "unresolved" not in result:
        for steps in args.steps:
            for alpha, beta in ((0., 0.), (result["alpha_per_s"], result["beta_s"])):
                row = transient(run, steps, 6.e-6, density=args.density, mass="consistent",
                                alpha_per_s=alpha, beta_s=beta, heat_order=2)
                print(json.dumps(row, allow_nan=False), flush=True)
