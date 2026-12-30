"""Transfer prescribed sliding temperatures and check fixed mechanical residuals."""
import argparse
import json

import numpy as np
from scipy.linalg import expm, solve

from .shoe_partner_depth import body, slab_grid
from .shoe_partner_face import hat, study as faces
from .shoe_partner_feedback import _fixed_residuals, _motion, thermal_bins
from .shoe_partner_temperature import layout


def forward(C, K, ids, source, contact, ns, dt):
    """Augmented matrix exponential, independent of modal sensitivities."""
    n = len(C)
    metric = np.diag(C) if C.ndim == 1 else C
    old = np.zeros(n)
    states = [old]
    out = residual = 0.
    for q, g in zip(source, contact, strict=True):
        A = dt*K
        A[np.ix_(ids, ids)] += dt*g
        Q = np.zeros(n)
        Q[ids] = q
        B = np.zeros((2*n+1, 2*n+1))
        B[:n, :n] = -solve(metric, A, assume_a="pos")
        B[:n, -1] = solve(metric, Q, assume_a="pos")
        B[n:2*n, :n] = np.eye(n)
        z = expm(B) @ np.r_[old, np.zeros(n), 1.]
        T, mean = z[:n], z[n:2*n]
        residual = max(residual, float(abs(metric @ (T-old)+A @ mean-Q).max()))
        out += dt*(g @ mean[ids])[ids < ns].sum()
        states.append(T)
        old = T
    return np.array(states), metric, float(out), residual


def basis(x, shoe):
    """Original mechanical shoe tetrahedra or depth-uniform platen sheet."""
    if not shoe:
        # The mechanical sheet enumerates z first, unlike the contact.
        return np.array([hat(p[1:], 1)[[0, 2, 1, 3]] for p in x])
    scaled = x/[.02, .01, .01]
    order = np.argsort(-scaled, axis=1)
    coordinates = np.take_along_axis(scaled, order, axis=1)
    bary = -np.diff(np.c_[np.ones(len(x)), coordinates, np.zeros(len(x))], axis=1)
    ids = np.c_[np.zeros(len(x), dtype=int), np.cumsum(1 << order, axis=1)]
    result = np.zeros((len(x), 8))
    np.put_along_axis(result, ids, bary, axis=1)
    return result


def project(M, P, T, capacity, fit):
    """Two discrete restrictions with the same total stored heat."""
    loads = P.T @ M
    raw = solve(loads @ P, loads, assume_a="pos") if fit else loads/loads.sum(axis=1)[:, None]
    # On a nonnested mesh, even a fit reproducing constants need not
    # conserve energy measured on the original mechanical chart.
    values = T @ raw.T
    error = T @ M.sum(axis=0)-values @ capacity
    corrected = values+error[:, None]/capacity.sum()
    return corrected, error


def metric_for(grid, depth, plane, shoe, choice, original):
    """Choose transfer weights independently of the thermal evolution."""
    if choice == "same":
        return original
    if choice == "lumped":
        return np.diag(original.sum(axis=0))
    if choice != "consistent":
        raise ValueError("unknown transfer metric")
    ids = np.unique(grid["faces"]["x+" if shoe else "x-"])
    yz = np.array(grid["nodes_m"])[ids, 1:]
    return body(yz, depth, shoe, True, plane=plane)[0]


def snapshots(rows, settings):
    """Prescribed-motion heat evolution at the mechanical endpoints."""
    capture = {}
    bins = settings["bins"]
    case = faces({"path": rows}, thermal_capture=capture, **settings)["cases"]["path"]
    bank = capture["path"]
    history = bank.pop("history")
    T, metric, out, residual = forward(**bank)
    stride = 2*bins//(len(rows)-1)
    T = T[::stride]
    return T, metric, out, residual, bank["ns"], history, case


def study(rows, depth=(8, 8), plane=2, plate_plane=2, bins=4, strip_order=2,
          cuts_m=(1e-5, 2e-5, 3e-5), allocation=1, consistent=True, reference=False, transfer="same"):
    phase = 1-abs(np.linspace(-1., 1., len(rows)))
    if (len(rows) not in (3, 5) or any(
            row["rock_rad"] != (2*f-1)*2e-5 or row["platen"]["E_Pa"] != 7e9
            or row["mu"] != .2 for f, row in zip(phase, rows))):
        raise ValueError("use the original, split or corrected rocking benchmark motion")
    settings = dict(depth=depth, plane=plane, plate_plane=plate_plane, bins=bins,
                    strip_order=strip_order, cuts_m=cuts_m, allocation=allocation,
                    consistent=consistent)
    T, metric, out, residual, n, history, case = snapshots(rows, settings)
    stride = 2*bins//(len(rows)-1)
    rule = rows[-1]["partner"]["resident"]["reentry"]

    def errors(field, vectors=None):
        check = _motion(phase, field[:, :8], field[:, 8:], rows, np.finfo(float).max, rule, 1e-5,
                        free_residuals=vectors)
        return _fixed_residuals(rows, check)

    old = np.array([[0.]*12]+[r["end_K"] for r in history])[::stride]
    result = dict(inputs=dict(settings, transfer=transfer), out_J=out, adjoint_difference_J=out-case["refined_J"],
                  residual_J=residual, common_coarse_residual_N=errors(old),
                  saved_residual_N=[row["residual_N"][-1] for row in rows])
    if reference:
        # Reconstruct the original endpoint-dependent partitions on
        # their original four bins per stroke, even in a new time study.
        legs = thermal_bins(rows, 8//(len(rows)-1), 4, .8723134332533325, True,
                            duration_s=.002/(len(rows)-1))
        field = np.array([[0.]*12]+[leg["bins"][-1]["end_K"] for leg in legs])
        result["reference_residual_N"] = errors(field)
    c = layout(rows)[2]
    if transfer == "overlap":
        from .shoe_partner_moments import moments
        overlap = [moments(d, p, j == 0) for j, (d, p) in enumerate(
            zip(depth, [plane, plate_plane], strict=True))]
        result["cell_means_K"] = np.column_stack(
            (T[:, :n] @ overlap[0][0].T, T[:, n:] @ overlap[1][0].T)).tolist()
        direct = []
        check = _motion(phase, None, None, rows, np.finfo(float).max, rule, 1e-5,
                        cell_path_K=result["cell_means_K"], free_residuals=direct)
        result["direct_residual_N"] = _fixed_residuals(rows, check)
        result["direct_components_N"] = np.array(direct).tolist()
    for label, fit in (("average", False), ("fit", True)):
        blocks = []
        diagnostics = []
        for j, (idx, coarse) in enumerate([(slice(0, n), c[:8]), (slice(n, None), c[8:])]):
            grid = slab_grid(depth[j], j == 0, [plane, plate_plane][j])
            P = basis(np.asarray(grid["nodes_m"]), j == 0)
            M = metric[idx, idx]
            fine = T[:, idx]
            if transfer == "overlap":
                _, B, G = overlap[j]
                field = fine @ (solve(G, B, assume_a="pos") if fit else B/G.sum(axis=1)[:, None]).T
                error = fine @ M.sum(axis=0)-field @ coarse
            else:
                weights = metric_for(grid, depth[j], [plane, plate_plane][j], j == 0, transfer, M)
                field, error = project(weights, P, fine, coarse, fit)
            shift = np.zeros_like(error) if transfer == "overlap" else error/coarse.sum()
            blocks.append(field)
            diagnostics.append(dict(raw_error_J=error.tolist(), shift_K=shift.tolist(),
                                    raw_min_K=float((field-shift[:, None]).min()),
                                    final_error_J=(fine @ M.sum(axis=0)-field @ coarse).tolist(),
                                    fine_min_K=float(fine.min()), fine_max_K=float(fine.max()),
                                    min_K=float(field.min()), max_K=float(field.max())))
        merged = np.column_stack(blocks)
        vectors = []
        result[label] = dict(residual_N=errors(merged, vectors), bodies=diagnostics, rises_K=merged.tolist())
        if transfer == "overlap":
            difference = np.subtract(direct, vectors)
            result[label]["load_minus_direct_N"] = difference.tolist()
            result[label]["load_error_N"] = abs(difference).max(axis=1).tolist()
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths")
    parser.add_argument("--path", default="corrected")
    parser.add_argument("--depth", type=int, nargs=2, default=(8, 8))
    parser.add_argument("--plane", type=int, default=2)
    parser.add_argument("--plate-plane", type=int, default=2)
    parser.add_argument("--bins", type=int, default=4)
    parser.add_argument("--strip-order", type=int, default=2)
    parser.add_argument("--cuts-m", type=float, nargs="+", default=[1e-5, 2e-5, 3e-5])
    parser.add_argument("--allocation", type=int, default=1)
    parser.add_argument("--transfer", choices=("same", "consistent", "lumped", "overlap"), default="same")
    parser.add_argument("--reference", action="store_true")
    parser.add_argument("--lumped", dest="consistent", action="store_false")
    args = vars(parser.parse_args())
    with open(args.pop("paths"), encoding="utf-8") as stream:
        rows = json.load(stream)[args.pop("path")]
    print(json.dumps(study(rows, **args), allow_nan=False))
