"""Retest asymmetric prism candidates at common watts after cell refinement."""
import argparse
import json

import numpy as np
from scipy.optimize import root

from .feedback_solid import absorb
from .feedback_solid_parity import check, full_kernel


def remap(T, target):
    """Exact rectangular averages of a piecewise constant initial temperature."""
    old = np.asarray(T, float)
    n = len(old)
    if old.shape != (n, n) or not n or type(target) is not int or target < 1:
        raise ValueError("square grid and positive target size required")
    # Integer boundaries in units of 1/(n*target).
    a = target*np.arange(n+1)
    b = n*np.arange(target+1)[:, None]
    width = np.minimum(a[1:], b[1:])-np.maximum(a[:-1], b[:-1])
    P = np.maximum(0., width)/n
    return 300.+P @ (old-300.) @ P.T


def retest(G, watts, initial):
    T = np.asarray(initial)
    n = len(T)
    weight = np.full(n*n, watts)
    if not 0 < watts < np.inf or T.shape != (n, n) or not np.isfinite(T).all():
        raise ValueError("positive power and finite square seed required")

    def residual(d):
        return d-G @ absorb(weight, np.zeros_like(d), 300.+d)

    row = dict(start_mean_K=float(T.mean()), start_inversion_K=float(abs(T-T[::-1, ::-1]).max()))
    try:
        fit = root(residual, T.ravel()-300., tol=1e-10)
        d = fit.x.reshape(n, n)
        row.update(calls=fit.nfev, residual_K=float(abs(fit.fun).max()))
        if not fit.success or row["residual_K"] > 1e-7:
            raise RuntimeError(fit.message)
        row.update(diagonal_K=float(abs(d-d[::-1, ::-1].T).max()),
                   inversion_K=float(abs(d-d[::-1, ::-1]).max()), mean_K=float(300.+d.mean()),
                   temperature_K=(300.+d).tolist())
        if row["diagonal_K"] > 1e-7:
            row["unresolved"] = "diagonal symmetry lost"
    except (RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
        row.update(unresolved=str(exc))
    return row


def compare(targets, modes=128, amplitude=.25):
    source = check(2, modes, np.arange(1., 24., .25).tolist(), amplitude)
    trials = []
    for m in targets:
        if type(m) is not int or m < 1:
            raise ValueError("positive integer refinement required")
        G = full_kernel(m, modes)
        for row in source["rows"]:
            if "pair" not in row:
                continue
            item = dict(m=m, source_K=row["mean_K"])
            trials.append(item)
            pair = row["pair"]
            if any("unresolved" in x for x in pair):
                item["unresolved"] = "source pair unresolved"
                continue
            watts = sum(x["incident_W"] for x in pair)/2
            states = [retest(G, watts, remap(x["temperature_K"], 2*m)) for x in pair]
            item.update(incident_W=watts, states=states)
            if not any("unresolved" in x for x in states):
                a, b = [np.array(x["temperature_K"]) for x in states]
                item.update(difference_K=float(abs(a-b).max()),
                            inverse_difference_K=float(abs(a-b[::-1, ::-1]).max()))
    return dict(source=source, trials=trials)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--targets", type=int, nargs="+", default=[2, 3, 4, 6])
    p.add_argument("--modes", type=int, default=128)
    p.add_argument("--amplitude", type=float, default=.25)
    print(json.dumps(compare(**vars(p.parse_args())), allow_nan=False))
