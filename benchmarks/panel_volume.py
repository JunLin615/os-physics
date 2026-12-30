"""Independent 3D tensor Q2 check of the cold-start bead experiments."""
import argparse
import json
from inspect import signature

import numpy as np
from scipy.linalg import eigh
from scipy.sparse.linalg import LinearOperator, gmres

from .panel_readout import discrete, check
from .panel_tensor import axis


def step(transform, time, count=24):
    """Parabolic inverse Laplace contour s=(2+i v)^2/time, |v|<=8."""
    if type(count) is not int or count < 1 or not 0 < time < np.inf:
        raise ValueError("positive contour count and time required")
    dv = 8/count
    total = 0.
    for j in range(count+1):
        z = 2+1j*j*dv
        weight = .5 if j in (0, count) else 1.
        total += weight*(np.exp(z*z)*z*transform(z*z/time)).real
    return float(total*2*dv/(np.pi*time))


def transverse(n, lo, hi):
    """Fit both edges to knots and extract the covered mass block."""
    knots = np.unique(np.round(np.r_[np.linspace(0, 1, n+1), lo, hi], 14))
    x, mass, stiffness, _ = axis(knots, 2)
    rates, modes = eigh(stiffness, mass)
    indices = np.flatnonzero((knots >= lo) & (knots <= hi))
    cut = knots[indices]
    width = hi-lo
    patch = np.zeros_like(mass)
    idx = slice(2*indices[0], 2*indices[-1]+1)
    patch[idx, idx] = width*axis((cut-lo)/width, 2)[1]
    return x, mass, rates, modes, patch


def model(nx, ny, nz, h=10000., bead=.1, rejected=.05, depth_contrast=0., *,
          wire_J_K=None, lag_s=0., cells=64, direct_W=None):
    check(wire_J_K, lag_s)
    if not all(type(n) is int and n >= 1 for n in (nx, ny, nz)):
        raise ValueError("positive element counts required")
    if not (0 <= h < np.inf and 0 <= bead <= 1 and 0 <= rejected <= 1-bead):
        raise ValueError("check contact and fractions")
    _, mx, kx, _ = axis(1-np.linspace(1, 0, nx+1)**2, 2)
    kx[0, 0] += 1
    kx[-1, -1] += 1
    rx, vx = eigh(kx, mx)
    y, my, ry, vy, py = transverse(ny, .55, .95)
    z, mz, rz, vz, pz = transverse(nz, 0., .5)
    # On unit coordinates C=1 J/K and kL=0.1 W/K.
    rates = .1*(rx[:, None, None]+ry[None, :, None]+rz)
    load = 2*(y-.5)
    covered = np.outer(py @ load, pz.sum(axis=1))
    face = np.outer(my @ load, mz.sum(axis=1))-(bead+rejected)*covered
    incoming = vy.T @ face @ vz
    contact = h*1.e-4
    if not -1 <= depth_contrast <= 1 or (depth_contrast and nz % 4):
        raise ValueError("contrast in [-1,1] and a fitted quarter-depth knot required")
    weighted = contact*pz
    if depth_contrast:
        low = np.zeros_like(pz)
        n = nz//4
        low[:2*n+1, :2*n+1] = .25*axis(np.linspace(0., 1., n+1), 2)[1]
        weighted += contact*depth_contrast*(2*low-pz)
    w = np.outer(vy.T @ py.sum(axis=1), vz.T @ weighted.sum(axis=1))
    Y, Z = vy.T @ py @ vy, vz.T @ (weighted-.1*pz) @ vz
    direct = bead*covered.sum()
    if direct_W is not None:
        if not 0 <= direct_W < np.inf:
            raise ValueError("use a finite nonnegative bead power")
        incoming.fill(0.)
        direct = direct_W
    area = py.sum()*pz.sum()

    tolerance = {"rtol" if "rtol" in signature(gmres).parameters else "tol": 1e-12}

    def transform(s):
        # Solve for the face temperature modes, bead and wire together.
        impedance = np.sum(vx[-1, :, None, None]**2/(rates+s), axis=0)

        # Default midpoint lead, or a condensed distributed wire with
        # bead-end consistent capacity and prescribed bath temperature.
        if wire_J_K is None:
            diagonal, coupling, interior = .02, -.02, .002*s+.04
        else:
            diagonal, coupling, interior = discrete(s, wire_J_K, cells), 0., 1.

        def apply(v):
            t = v[:-2].reshape(w.shape)
            p, lead = v[-2:]
            flux = Y @ t @ Z-p*w
            return np.r_[(t+impedance*flux).ravel(),
                         (.00205*s+diagonal+contact*area)*p-np.sum(w*t)+coupling*lead,
                         interior*lead+coupling*p]

        rhs = np.r_[(impedance*incoming).ravel(), direct, 0.]
        A = LinearOperator((len(rhs), len(rhs)), matvec=apply, dtype=complex)
        result, info = gmres(A, rhs, atol=0., maxiter=10, **tolerance)
        if info or np.linalg.norm(apply(result)-rhs) > 2e-12*np.linalg.norm(rhs):
            raise ArithmeticError(f"unresolved boundary system at {s}")
        return result[-2]/s/(1+lag_s*s)

    return transform


def experiment(nx, ny, nz, count=24, **params):
    transform = model(nx, ny, nz, **params)
    def rise(t):
        return step(transform, t, count)
    switch, short = rise(.1), rise(.02)
    return dict(switch=switch, final=rise(.2)-switch, short=short, cooling=rise(.04)-short)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nx", type=int, default=10)
    parser.add_argument("--ny", type=int, default=20)
    parser.add_argument("--nz", type=int, nargs="+", default=[2, 4, 8])
    parser.add_argument("--count", type=int, nargs="+", default=[24])
    args = parser.parse_args()
    for nz in args.nz:
        for count in args.count:
            data = experiment(args.nx, args.ny, nz, count)
            print(json.dumps(dict(nx=args.nx, ny=args.ny, nz=nz, count=count,
                                  rise_K=data), allow_nan=False), flush=True)
