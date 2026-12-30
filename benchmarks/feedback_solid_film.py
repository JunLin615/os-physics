"""Symmetric cell-averaged film feedback using the reflected prism heat kernel."""
import argparse
import json

import numpy as np
from scipy.optimize import root, brentq

from .feedback_solid import L, absorb


def kernel(m, modes, width=.16, *, odd_x=False, odd_y=False, paired=False):
    """One beam quadrant with selected reflection parity about each midline."""
    if type(m) is not int or m < 1 or type(modes) is not int or modes < 0 or not 0 < width <= 1:
        raise ValueError("positive grid, nonnegative mode limit and valid spot width required")
    # Average normalized cosines over each radial interval. The common
    # sign from centering cancels between source and observation.
    def axis(odd):
        # Keep indices 0..2*modes of the full-column cosine expansion.
        p = np.arange(modes if odd else modes+1, dtype=float)+(.5 if odd else 0.)
        a = width/(2*m)
        trig = np.sin if odd else np.cos
        B = trig(2*np.pi*a*(np.arange(m)[:, None]+.5)*p)*np.sinc(a*p)
        B[:, 0 if odd else 1:] *= np.sqrt(2.)
        return p, B

    p, X = axis(odd_x)
    q, Y = axis(odd_y)
    if paired:
        # Sum over q then p, pairing source/receiver indices along
        # each axis. The original direct contraction remains available.
        yy = (Y[:, None]*Y[None, :]).reshape(m*m, len(q))
        rows = np.empty((len(p), m*m))
        for j in range(0, len(p), 128):
            wave = 2*np.pi*np.hypot(p[j:j+128, None], q)
            D = np.divide(np.tanh(wave), wave, out=np.ones_like(wave), where=wave > 0)
            rows[j:j+128] = D @ yy.T
        xx = (X[:, None]*X[None, :]).reshape(m*m, len(p))
        G = (xx @ rows).reshape(m, m, m, m).transpose(0, 2, 1, 3)
        return G.reshape(m*m, m*m)/(100.*L*m*m)

    G = np.zeros((m*m, m*m))
    for j in range(0, len(p), 32):
        wave = 2*np.pi*np.hypot(p[j:j+32, None], q)
        D = np.divide(np.tanh(wave), wave, out=np.ones_like(wave), where=wave > 0)
        A = np.kron(X[:, j:j+32], Y)
        G += (A*D.ravel()) @ A.T
    # Incident power on the full laboratory square. The triangular prism
    # intercepts half and reflection gives the other half.
    return G/(100.*L*m*m)


def solve_mean(G, rise, initial, h=.0001):
    """Parametrize local candidates by mean temperature instead of power."""
    if not 0 < h < 1 or not 0 < rise < 60:
        raise ValueError("check mean rise and derivative step")
    ones = np.ones(len(G))

    def source(d):
        return absorb(ones, np.zeros_like(d), 300.+d)

    def residual(d):
        load = G @ source(d)
        return d-rise*load/load.mean()

    fit = root(residual, initial, tol=1e-10)
    if not fit.success or abs(fit.fun).max() > 1e-7:
        raise RuntimeError(f"unresolved mean: {fit.message}")
    d = fit.x
    grid = d.reshape(int(np.sqrt(len(d))), -1)
    symmetry_error = float(abs(grid-grid.T).max())
    if symmetry_error > 1e-7:
        raise RuntimeError("diagonal reflection unresolved")
    q = source(d)
    f = G @ q
    watts = float(rise/f.mean())
    derivative = (source(d+h)-source(d-h))/(2*h)
    J = np.eye(len(G))-watts*G*derivative
    augmented = np.block([[J, -f[:, None]], [ones[None, :]/len(G), np.zeros((1, 1))]])
    tangent = np.linalg.solve(augmented, np.r_[np.zeros(len(G)), 1.])
    return dict(mean_K=300.+rise, incident_W=watts, absorbed_W=float(watts*q.mean()/2),
                slope_W_K=float(tangent[-1]), residual_K=float(abs(d-watts*f).max()),
                symmetry_error_K=symmetry_error, temperature_K=(300.+d).tolist())


def crossings(G, rows, key, value):
    for a, b in zip(rows, rows[1:]):
        if key not in a or key not in b or (a[key]-value)*(b[key]-value) > 0:
            continue
        low, high = a["mean_K"], b["mean_K"]
        report = dict(bracket_K=[low, high])
        def evaluate(mean):
            t = (mean-low)/(high-low)
            start = (1-t)*np.array(a["temperature_K"])+t*np.array(b["temperature_K"])
            return solve_mean(G, mean-300., start-300.)
        try:
            mean = brentq(lambda x: evaluate(x)[key]-value, low, high, xtol=1e-10)
            state = evaluate(mean)
            report.update(state)
            if abs(state[key]-value) > 1e-7:
                report.update(unresolved="crossing residual")
        except (RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
            report.update(unresolved=str(exc))
        yield report


def scan(m, modes, rises, watts=4.):
    return _scan(kernel(m, modes), m, modes, rises, watts)


def _scan(G, m, modes, rises, watts):
    if len(rises) < 2 or not np.all(np.diff(rises) > 0) or not 0 < watts < np.inf:
        raise ValueError("use increasing mean rises and positive incident power")
    initial = G.sum(axis=1)
    rows = []
    for rise in rises:
        try:
            row = solve_mean(G, rise, rise*initial/initial.mean())
            initial = np.array(row["temperature_K"])-300.
        except (RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
            row = dict(mean_K=300.+rise, unresolved=str(exc))
        rows.append(row)
    return dict(m=m, modes=modes, rows=rows, target_W=watts,
                candidates=list(crossings(G, rows, "incident_W", watts)),
                turns=list(crossings(G, rows, "slope_W_K", 0.)))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--m", type=int, nargs="+", default=[1, 2, 4])
    p.add_argument("--modes", type=int, default=128)
    p.add_argument("--rises", type=float, nargs="+", default=np.arange(1., 21., .5).tolist())
    p.add_argument("--watts", type=float, default=4.)
    args = p.parse_args()
    for m in args.m:
        print(json.dumps(scan(m, args.modes, args.rises, args.watts), allow_nan=False), flush=True)
