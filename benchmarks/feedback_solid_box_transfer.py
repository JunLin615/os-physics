"""Transfer all four-cell prism candidates to denser fixed-power models."""
import argparse
import json

import numpy as np
from scipy.optimize import root

from .feedback_solid_boxes import search
from .feedback_solid_film import kernel
from .feedback_solid_rebalance import film
from .feedback_solid_reseed import remap


def square_kernel(m, modes):
    """Reconstruct full square action by orthogonal reflection projections."""
    cells = np.arange(-m, m)
    ids = np.where(cells < 0, -1-cells, cells)
    i = (m*ids[:, None]+ids).ravel()
    G = np.zeros((len(i), len(i)))
    for ox in (False, True):
        for oy in (False, True):
            sign = np.sign(cells+.5)
            s = np.outer(sign**int(ox), sign**int(oy)).ravel()
            g = kernel(m, modes, odd_x=ox, odd_y=oy, paired=True)
            G += g[np.ix_(i, i)]*np.outer(s, s)/4
    return G


def transfer(source, m, modes, separation=1e-6):
    starts = (remap(np.array(seed["temperature_K"]).reshape(2, 2), 2*m)
              for seed in source["candidates"])
    return solve_starts(m, modes, source["watts"], starts, separation)


def solve_starts(m, modes, watts, starts, separation=1e-6):
    if not 0 < watts < np.inf:
        raise ValueError("positive finite watts required")
    if not 0 < separation < np.inf:
        raise ValueError("positive finite field separation required")
    n = 2*m
    G = square_kernel(m, modes)
    grid = np.arange(n*n).reshape(n, n)
    unique, index = np.unique(np.minimum(grid, grid[::-1, ::-1].T).ravel(), return_inverse=True)
    I = np.eye(len(unique))
    H = watts*G[unique] @ I[index]
    candidates, trials = [], []

    def residual(T):
        if np.any((T < 300.) | (T > 360.)):
            raise ValueError("outside synthetic film range")
        q, slope = film(T)
        return T-300.-H @ q, I-H*slope

    for j, initial in enumerate(starts):
        row = dict(source=j)
        trials.append(row)
        try:
            initial = np.asarray(initial, float)
            if initial.shape != (n, n) or not np.isfinite(initial).all():
                raise ValueError("finite square temperature seed required")
            if abs(initial-initial[::-1, ::-1].T).max() > 1e-7:
                raise ValueError("seed violates prism diagonal")
            fit = root(residual, initial.ravel()[unique], jac=True, tol=1e-11)
            T = fit.x[index]
            error = float(abs(T-300.-watts*G @ film(T)[0]).max())
            row.update(calls=fit.nfev, residual_K=error)
            if not fit.success or error > 1e-8:
                raise RuntimeError(fit.message)
            for k, prior in enumerate(candidates):
                if abs(T-prior["temperature_K"]).max() <= separation:
                    row["candidate"] = k
                    break
            else:
                row["candidate"] = len(candidates)
                candidates.append(dict(mean_K=float(T.mean()), inversion_K=float(abs(T-T[::-1]).max()),
                                       temperature_K=T.tolist()))
        except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            row["unresolved"] = str(exc)
    return dict(m=m, modes=modes, separation_K=separation, candidates=candidates, trials=trials)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--m", nargs="+", type=int, default=[2, 4, 6, 8, 10])
    p.add_argument("--modes", type=int, default=256)
    p.add_argument("--watts", type=float, default=3.995)
    args = p.parse_args()
    source = search(args.watts, args.modes)
    print(json.dumps(dict(source=source, targets=[transfer(source, m, args.modes) for m in args.m]),
                     allow_nan=False))
