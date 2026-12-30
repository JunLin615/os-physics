"""Re-evaluate film absorption inside each thermal source cell at fixed power."""
import argparse
import json

import numpy as np
from scipy.optimize import brentq, root

from .feedback_solid_fine import study as nearby
from .feedback_solid_film import kernel
from .feedback_solid_rebalance import film


def operators(m, modes, split):
    if type(split) is not int or split < 1:
        raise ValueError("positive integer subdivisions required")
    # Replicate the source density on equal-area children. Sum kernel
    # columns by parent before the nonlinear solve.
    P = np.repeat(np.eye(m), split, axis=0)
    P = np.kron(P, P)
    G = kernel(m*split, modes, paired=True)
    return P.T/split**2, G @ P


def resolve(A, H, watts, seed):
    """Solve in parent absorptance coordinates, retaining child temperatures."""
    def response(q):
        T = 300.+watts*(H @ q)
        if T.min() < 300. or T.max() > 360.:
            raise ValueError("outside synthetic film range")
        return T, *film(T)

    def residual(q):
        _, value, slope = response(q)
        return q-A @ value, np.eye(len(q))-watts*(A*slope) @ H

    start = film(seed)[0]
    initial, first, _ = response(start)
    row = dict(seed_mean_K=float(seed.mean()), frozen_mean_K=float(initial.mean()),
               frozen_shift_W=float(watts*(first-start[np.argmax(A, axis=0)]).mean()/2),
               frozen_max_spread_K=float(abs(initial-(A @ initial)[np.argmax(A, axis=0)]).max()))
    try:
        fit = root(residual, start, jac=True, tol=1e-11)
        error = float(abs(fit.fun).max())
        row.update(calls=fit.nfev, residual_fraction=error)
        if not fit.success or error > 1e-9:
            raise RuntimeError(fit.message)
        T, q, _ = response(fit.x)
        n = int(np.sqrt(len(T)))
        symmetry = float(abs(T.reshape(n, n)-T.reshape(n, n).T).max())
        row.update(symmetry_K=symmetry, mean_K=float(T.mean()), peak_K=float(T.max()),
                   absorbed_W=float(watts*q.mean()/2), parent_absorptance=fit.x.tolist(),
                   parent_temperature_K=(A @ T).tolist(),
                   child_residual_K=float(abs(T-300.-watts*(H @ (A @ q))).max()))
        if symmetry > 1e-7 or row["child_residual_K"] > 1e-7:
            row["unresolved"] = "diagonal symmetry or child heat balance failed"
    except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
        row["unresolved"] = str(exc)
    return row


def mean_state(A, H, rise):
    """Normalize the child temperature rise while solving for parent loads."""
    def residual(q):
        field = H @ q
        T = 300.+rise*field/field.mean()
        if T.min() < 300. or T.max() > 360.:
            raise ValueError("outside synthetic film range")
        return q-A @ film(T)[0]

    fit = root(residual, np.full(len(A), .15), tol=1e-11)
    if not fit.success or abs(fit.fun).max() > 1e-9:
        raise RuntimeError(fit.message)
    field = H @ fit.x
    watts = rise/field.mean()
    T = 300.+watts*field
    n = int(np.sqrt(len(T)))
    if abs(T.reshape(n, n)-T.reshape(n, n).T).max() > 1e-7:
        raise RuntimeError("diagonal symmetry lost")
    D = A*film(T)[1]
    J = np.eye(len(A))-watts*D @ H
    matrix = np.block([[J, -(D @ field)[:, None]],
                       [watts*H.mean(axis=0)[None], np.array([[field.mean()]])]])
    slope = np.linalg.solve(matrix, np.r_[np.zeros(len(A)), 1.])[-1]
    return dict(mean_K=300.+float(rise), watts=float(watts), slope_W_K=float(slope),
                residual_fraction=float(abs(fit.fun).max()))


def study(m=8, modes=1024, splits=(1, 2, 4), watts=3.995):
    source = nearby(m, modes, watts)
    G = kernel(m, modes, paired=True)
    seeds = [np.asarray(r["temperature_K"]) for r in source.get("candidates", [])
             if "unresolved" not in r and "fixed_unresolved" not in r]
    rows = []
    for split in splits:
        A, H = operators(m, modes, split)
        trials = []
        rows.append(dict(split=split, kernel_error_K_W=float(abs(A @ H-G).max()), trials=trials))
        if not seeds:
            rows[-1]["unresolved"] = "no verified unsplit seeds"
        try:
            rise = brentq(lambda t: mean_state(A, H, t)["slope_W_K"], 17.4, 17.7, xtol=1e-9)
            turn = mean_state(A, H, rise)
            if abs(turn["slope_W_K"]) > 1e-7:
                raise RuntimeError("turn slope unresolved")
            rows[-1]["turn"] = turn
        except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            rows[-1]["turn_unresolved"] = str(exc)
        for seed in seeds:
            try:
                trials.append(resolve(A, H, watts, seed))
            except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
                trials.append(dict(seed_mean_K=float(seed.mean()), unresolved=str(exc)))
    return dict(source=source, rows=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--m", type=int, nargs="+", default=[4, 6, 8])
    p.add_argument("--modes", type=int, default=1024)
    p.add_argument("--splits", type=int, nargs="+", default=[1, 2, 4])
    p.add_argument("--watts", type=float, default=3.995)
    args = vars(p.parse_args())
    for m in args.pop("m"):
        print(json.dumps(study(m, **args), allow_nan=False), flush=True)
