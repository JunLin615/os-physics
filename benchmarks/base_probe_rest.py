"""Energy allowance for the exact forced response of stored fourth-pulse modes."""
import argparse
from fractions import Fraction as Q
import json

import numpy as np
from scipy.linalg import solve
from scipy.sparse import csr_matrix

from .base_probe_gap import dual_norm, root_upper, upward
from .base_probe_rest_time import propagate
from .base_probe_reversal import COUNT, LIMIT, patch_system
from .base_probe_staggered import CROSS


L = np.longdouble


def size(x):
    return np.sqrt(np.sum(x*x, axis=0))


def product(a, x):
    """Sparse ordinary extended dot products and an absolute rounding allowance."""
    if np.diff(a.indptr).max() > 4096 or x.dtype != L or a.dtype != L:
        raise ValueError("expected extended products of length at most 4096")
    y = a @ x
    return y, (1+np.diff(a.indptr).max())*L(1.2e-19)*(abs(a) @ abs(x))+L(1e-300)


def factor(m, stride):
    """Check a bidiagonal square root along the independent mass chains."""
    # Verify M - 1e-6 I positive by rational elimination on a smaller rounded matrix.
    shifted = m.copy()
    d = np.diag_indices(len(m))
    shifted[d] = np.nextafter(shifted[d]-1.01e-6, -np.inf)
    dual_norm(shifted, stride, [Q()]*len(m))
    diag = m[d].astype(L)
    link = np.r_[np.zeros(stride, L), np.diag(m, -stride)]
    root = np.zeros_like(diag)
    lower = np.zeros_like(diag)
    for i in range(len(m)):
        if i >= stride:
            lower[i] = link[i]/root[i-stride]
        root[i] = np.sqrt(diag[i]-lower[i]**2)
    if not (max(diag) <= 10 and max(abs(root**2+lower**2-diag)) < 1e-14
            and max(abs(root[:-stride]*lower[stride:]-link[stride:])) < 1e-14):
        raise ArithmeticError("mass factor residual")

    def norm(r, error):
        # Verify L y = r, then use M >= 1e-6 I and LL' <= (1+1e-7) M.
        y = np.empty_like(r)
        for i in range(len(m)):
            old = lower[i]*y[i-stride] if i >= stride else 0
            y[i] = (r[i]-old)/root[i]
        envelope = np.empty_like(error)
        for i in range(len(m)):
            old = abs(lower[i])*envelope[i-stride] if i >= stride else 0
            envelope[i] = (error[i]+old)/root[i]
        back = root[:, None]*y
        back[stride:] += lower[stride:, None]*y[:-stride]
        discrepancy = abs(back-r)+L(1e-16)*(abs(y)+abs(r))+L(1e-300)
        discrepancy[stride:] += L(1e-16)*abs(y[:-stride])
        return L(1.000001)*(size(y)+size(envelope))+1001*size(discrepancy)

    return norm


def study(p, data, count=None, *, assembly=False):
    if np.finfo(L).nmant < 63 or p not in (5, 7):
        raise ValueError("require p5 or p7 and at least 64 significant bits")
    s = patch_system(p)
    m, k = s["mass"], s["stiffness"]
    v = data[f"vectors_{p}"]
    lam = data[f"square_{p}"]
    n = len(m)
    if (v.shape != (n, n) or lam.shape != (n,) or not np.all(np.diff(lam) >= 0)
            or lam[0] <= 4002 or not np.isfinite(lam).all() or not np.max(abs(v)) <= 50
            or not np.array_equal(k, k.T) or not np.array_equal(m, m.T)
            or v.dtype != np.float64 or lam.dtype != np.float64):
        raise ValueError("expected complete ordered patch eigenbasis")
    if assembly:
        from .base_probe_assembly_box import assembly_box
        box = assembly_box(p, s)
    norm = factor(m, (p+1)**2)
    mass, stiff = [csr_matrix(a, dtype=L) for a in (m, k)]
    # Require good conditioning of the full coordinate change.
    gram_error = np.max(abs(v.T @ (m @ v)-np.eye(n)))
    if not (gram_error < 1e-6 and np.sum(v*v) < 3e6 and np.max(abs(m).sum(axis=1)) < 10):
        raise ArithmeticError("mass Gram error")
    residual = []
    for start in range(0, n, 128):
        cols = slice(start, start+128)
        x = np.asarray(v[:, cols], dtype=L, order="C")
        a, da = product(stiff, x)
        b, db = product(mass, x)
        if assembly:
            da += L(1.000001)*(box["stiffness"] @ abs(x))
            db += L(1.000001)*(box["mass"] @ abs(x))
        c = lam[cols]*b
        err = da+lam[cols]*db+L(1e-18)*(abs(a)+abs(c))
        residual.extend(norm(a-c, err))
    z = np.array(residual)
    if not size(z) < .1:
        raise ArithmeticError("insufficient separation")
    # Solve K h = read and check residual with K >= 4000 M.
    read = s["read"].T.astype(L)
    h = solve(k, s["read"].T, assume_a="pos").astype(L)
    kh, err = product(stiff, h)
    read_error = 0
    if assembly:
        err += L(1.000001)*(box["stiffness"] @ abs(h))
        read_error = box["read"].toarray().T
    miss = norm(kh-read, err+L(1e-16)*abs(read)+read_error)
    compliance = np.sqrt(np.sum(h*kh+abs(h)*(err+L(1e-15)*abs(kh)), axis=0))+miss/63
    if not np.max(compliance) < .01999:
        raise ArithmeticError("compliance exceeds study allowance")
    force = -CROSS.drive @ s["loads"]
    g = force @ v
    # Account for rounding of the physical two-axis drive before projection.
    load = -CROSS.drive.astype(L) @ s["loads"].astype(L)
    x, dx = product(csr_matrix(v, dtype=L), g.T.astype(L))
    f, df = product(mass, x)
    if assembly:
        df += L(1.000001)*(box["mass"] @ (abs(x)+dx)+box["loads"].T @ abs(CROSS.drive.T))
    missing = norm(f-load.T, df+abs(mass)@dx+L(1e-16)*abs(load.T))
    leakage = np.zeros_like(missing)
    if count is not None:
        if not (0 < count < n and lam[count]-lam[count-1] > 4):
            raise ArithmeticError("unresolved cut")
        sep = np.where(np.arange(n) < count, lam[count]-1-lam, lam-lam[count-1]-1)
        leakage = abs(g.astype(L)) @ (z/sep)
    duration = L(.028)
    # A step of height one gives |q| <= min(t²/2,2/lambda), |q'| <= min(t,1/sqrt(lambda)).
    left = np.maximum(0, duration-CROSS.times[:-1].astype(L))[:, None]
    square = lam[None, :count].astype(L)
    response = (np.minimum(left**3/6, 2*left/square)
                +L(.0001)*np.minimum(left**2/2, left/np.sqrt(square)))
    variation = abs(np.diff(g[:, :count].astype(L), axis=0))
    modal = z[:count]*np.sum(variation*response, axis=0)
    # Constant compliance cap per component, positive sums padded for final rounding.
    scale = L(.02001)
    first = scale*sum(modal[:2])
    rest = scale*sum(modal[2:])
    force_error = scale*duration*max(missing)
    cut_error = scale*duration*max(leakage)
    gates = CROSS.windows[-1]-np.array([0., 398.3])[:, None]/1000*1e-6
    trial = propagate(lam[:count], v[:, :count], g[:, :count], s["read"], gates,
                      read_error=box["read"] if assembly else None)
    extra = {}
    if assembly:
        extra["max_entry_radius"] = {key: float(value.max()) for key, value in box.items()}
    return dict(degree=p, count=count or n, trial_m=trial, gates_s=gates.tolist(),
                max_mass_gram=float(gram_error), **extra,
                residual_frobenius_per_s2=float(size(z)), first_pair_m=float(first),
                later_modes_m=float(rest), load_m=float(force_error), leakage_m=float(cut_error),
                each_axis_m=float(first+rest+force_error+cut_error))


def compare(low, high):
    radius = Q(low["each_axis_m"])+Q(high["each_axis_m"])
    results = []
    for x, y in zip(low["trial_m"], high["trial_m"], strict=True):
        intervals = [(Q(a)-Q(d)-radius, Q(b)-Q(c)+radius)
                     for (a, b), (c, d) in zip(x, y, strict=True)]
        lower = root_upper(sum(max(a, -b, Q())**2 for a, b in intervals))
        upper = root_upper(sum(max(abs(a), abs(b))**2 for a, b in intervals))
        lo = max(0., -upward(Q(1, 2**130)-lower))
        hi = upward(upper)
        results.append(dict(norm_m=[lo, hi], limit_m=LIMIT,
                            status="above" if lo > LIMIT else "within" if hi <= LIMIT else "unresolved"))
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive")
    parser.add_argument("--assembly", action="store_true", help="include rational patch assembly")
    args = parser.parse_args()
    with np.load(args.archive, allow_pickle=False) as data:
        low = study(5, data, COUNT, assembly=args.assembly)
        high = study(7, data, assembly=args.assembly)
        print(json.dumps(dict(low=low, high=high, gates=compare(low, high)), allow_nan=False))
