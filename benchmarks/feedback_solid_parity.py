"""Probe prism film perturbations that break the central reflection symmetry."""
import argparse
import json

import numpy as np
from scipy.optimize import root

from .feedback_solid import L, absorb
from .feedback_solid_film import kernel, _scan


def odd_mode(factor, state, step=.0001):
    t = np.array(state["temperature_K"])
    watts = np.full(len(t), state["incident_W"])
    if not 0 < step < 1:
        raise ValueError("positive derivative step below one kelvin required")

    def q(x):
        return absorb(watts, np.zeros_like(x), x)

    derivative = (q(t+step)-q(t-step))/(2*step)
    # G = L L.T, so G diag(dQ/dT) and L.T diag(dQ/dT) L are similar.
    values, vectors = np.linalg.eigh((factor.T*derivative) @ factor)
    return float(values[-1]), factor @ vectors[:, -1]


def full_kernel(m, modes):
    """All cosine indices on the original square with no parity reduction."""
    n = 2*m
    a = .16/n
    x = .42+(np.arange(n)+.5)*a
    p = np.arange(2*modes+1, dtype=float)
    B = np.cos(np.pi*x[:, None]*p)*np.sinc(.5*a*p)
    B[:, 1:] *= np.sqrt(2.)
    G = np.zeros((n*n, n*n))
    for j in range(0, len(p), 16):
        r = np.pi*np.hypot(p[j:j+16, None], p)
        D = np.divide(np.tanh(r), r, out=np.ones_like(r), where=r > 0)
        A = np.kron(B[:, j:j+16], B)
        G += (A*D.ravel()) @ A.T
    return G/(100.*L*n*n)


def asymmetric(G, symmetric, mode, amplitude):
    """Continue at a prescribed odd projection with power free."""
    m = int(np.sqrt(len(mode)))
    cells = np.arange(-m, m)
    ids = np.where(cells < 0, -1-cells, cells)
    ix = np.ix_(ids, ids)
    base = (np.array(symmetric["temperature_K"])-300.).reshape(m, m)[ix]
    odd = mode.reshape(m, m)[ix]*np.sign(cells[:, None]+.5)
    # Inversion odd, but even under (x,y) -> (-y,-x) as required by
    # reflection across the prism diagonal.
    v = (odd-odd.T).ravel()
    v /= v[np.argmax(abs(v))]
    initial = np.r_[base.ravel()+amplitude*v, symmetric["incident_W"]]

    def residual(x):
        d, watts = x[:-1], x[-1]
        source = absorb(np.full(len(d), watts), np.zeros_like(d), 300.+d)
        return np.r_[d-G @ source, v @ (d-base.ravel())/(v @ v)-amplitude]

    fit = root(residual, initial, tol=1e-10)
    d, watts = fit.x[:-1].reshape(2*m, 2*m), float(fit.x[-1])
    error = float(abs(fit.fun).max())
    if not fit.success or watts <= 0 or error > 1e-7:
        raise RuntimeError(f"asymmetric candidate unresolved: {fit.message}")
    diagonal = float(abs(d-d[::-1, ::-1].T).max())
    if diagonal > 1e-7:
        raise RuntimeError("prism diagonal symmetry unresolved")
    return dict(incident_W=watts, mean_K=float(300.+d.mean()), residual=error,
                diagonal_K=diagonal, inversion_K=float(abs(d-d[::-1, ::-1]).max()),
                temperature_K=(300.+d).tolist())


def check(m, modes, rises, amplitude=.25):
    if type(modes) is not int or modes < m or not 0 < amplitude < np.inf:
        raise ValueError("require at least one odd mode per radial cell and positive amplitude")
    G = kernel(m, modes)
    factor = np.linalg.cholesky(kernel(m, modes, odd_x=True))
    result = _scan(G, m, modes, rises, 4.)
    rows = result["rows"]
    full = None
    for index, row in enumerate(rows):
        if "unresolved" in row:
            continue
        try:
            row["odd_gain"], v = odd_mode(factor, row)
            if index and (row["odd_gain"]-1)*(rows[index-1].get("odd_gain", np.nan)-1) < 0:
                if full is None:
                    full = full_kernel(m, modes)
                row["pair"] = []
                for sign in (-1, 1):
                    member = dict(amplitude_K=sign*amplitude)
                    try:
                        member.update(asymmetric(full, row, v, sign*amplitude))
                    except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
                        member.update(unresolved=str(exc))
                    row["pair"].append(member)
        except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            row["odd_unresolved"] = str(exc)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--m", type=int, nargs="+", default=[2, 4, 6])
    p.add_argument("--modes", type=int, default=128)
    p.add_argument("--rises", nargs="+", type=float, default=np.arange(1., 24., .25).tolist())
    p.add_argument("--amplitude", type=float, default=.25)
    args = p.parse_args()
    for m in args.m:
        print(json.dumps(check(m, args.modes, args.rises, args.amplitude), allow_nan=False), flush=True)
