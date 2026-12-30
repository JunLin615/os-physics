"""Restore child-scale heat variations and track local film power crossings."""
import argparse
import json

import numpy as np
from scipy.optimize import brentq, root

from .feedback_solid_film import kernel
from .feedback_solid_rebalance import film
from .feedback_solid_subcell import operators


def state(K, rise):
    """Solve for normalized heating with an exact mean constraint."""
    profile = K.sum(axis=1)
    I = np.eye(len(K))

    def equations(d):
        if not np.all((d >= 0.) & (d <= 60.)):
            raise ValueError("outside synthetic film range")
        q, slope = film(300.+d)
        f = K @ q
        D = K*slope
        p = rise/f.mean()
        return d-p*f, I-p*(D-np.outer(f/f.mean(), D.mean(axis=0)))

    fit = root(equations, rise*profile/profile.mean(), jac=True, tol=1e-11)
    d = fit.x
    error, J = equations(d)
    grid = d.reshape(int(np.sqrt(len(d))), -1)
    if not fit.success or abs(error).max() > 1e-8 or abs(grid-grid.T).max() > 1e-7:
        raise RuntimeError(f"mean or symmetry unresolved: {fit.message}")
    q, slope = film(300.+d)
    f = K @ q
    tangent = np.linalg.solve(J, f/f.mean())
    p = rise/f.mean()
    dp = (1-p*(K @ (slope*tangent)).mean())/f.mean()
    return dict(mean_K=300.+rise, incident_W=float(p), slope_W_K=float(dp),
                residual_K=float(abs(error).max()), temperature_K=(300.+d).tolist())


def study(m, modes=1024, split=2, watts=3.995, fractions=(0., .5, 1.)):
    if not 0 < watts < np.inf or not all(0 <= x <= 1 for x in fractions):
        raise ValueError("positive finite power and fractions in [0,1] required")
    A, H = operators(m, modes, split)
    G = kernel(m*split, modes, paired=True)
    projected = H @ A
    rows = []
    for x in fractions:
        K = (1-x)*projected+x*G
        trials = []
        row = dict(fraction=x, trials=trials)
        rows.append(row)
        brackets = [(24., 24.5)]
        try:
            turn = brentq(lambda r: state(K, r)["slope_W_K"], 17.3, 17.8, xtol=1e-10)
            fold = state(K, turn)
            if abs(fold["slope_W_K"]) > 1e-7:
                raise RuntimeError("unresolved slope")
            row["turn"] = fold
            brackets = ([(turn, turn)] if fold["incident_W"] == watts else
                        [(17.3, turn), (turn, 17.8)]) + brackets
        except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            row["turn_unresolved"] = str(exc)

        for low, high in brackets:
            trial = dict(rise_bracket_K=[low, high])
            trials.append(trial)
            try:
                def offset(r):
                    return state(K, r)["incident_W"]-watts
                ends = [offset(low), offset(high)]
                trial["endpoint_offsets_W"] = ends
                if ends[0]*ends[1] > 0:
                    trial["unresolved"] = "target not bracketed"
                    continue
                r = brentq(offset, low, high, xtol=1e-10)
                s = state(K, r)
                trial.update(s)
                T = np.array(s["temperature_K"])
                q = film(T)[0]
                uniform = split**2*A.T @ (A @ q)
                source = (1-x)*uniform+x*q
                error = float(abs(T-300.-watts*(G @ source)).max())
                trial.update(absorbed_W=float(watts*source.mean()/2),
                             parent_balance=float(abs(A @ (source-q)).max()),
                             max_redistributed_fraction=float(abs(source-uniform).max()),
                             fixed_residual_K=error)
                if error > 1e-8 or trial["parent_balance"] > 1e-12:
                    trial["unresolved"] = "child heat or parent power imbalance"
            except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
                trial["unresolved"] = str(exc)
    return dict(m=m, modes=modes, split=split, watts=watts, rows=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--m", type=int, nargs="+", default=[4, 8])
    p.add_argument("--modes", type=int, default=1024)
    p.add_argument("--split", type=int, default=2)
    p.add_argument("--watts", type=float, default=3.995)
    p.add_argument("--fractions", type=float, nargs="+", default=[0., .5, 1.])
    args = vars(p.parse_args())
    for m in args.pop("m"):
        print(json.dumps(study(m, **args), allow_nan=False), flush=True)
