"""Local re-equilibration under omitted even thermal modes at fixed incident watts."""
import argparse
import json

from mpmath import iv
import numpy as np

from .feedback_solid import absorb
from .feedback_solid_film import kernel, solve_mean
from .feedback_solid_odd_tail import remainder


def film(T, arithmetic=np, *, curvature=False):
    """Normal-incidence absorptance and analytic derivative, scalar or interval."""
    n = 3.5+.005*(T-300)+.002j
    r, t = (1-n)/(1+n), (n-1.5)/(n+1.5)
    dr, dt = -.01/((1+n)*(1+n)), .015/((n+1.5)*(n+1.5))
    phase = 2j*arithmetic.pi*5000/532
    z = arithmetic.exp(phase*n)
    dz = phase*.005*z
    D = 1+r*t*z*z
    dD = (dr*t+r*dt)*z*z+2*r*t*z*dz
    R, U = (r+t*z*z)/D, (1+r)*(1+t)*z/D
    dR = (dr+dt*z*z+2*t*z*dz-R*dD)/D
    dU = ((dr*(1+t)+(1+r)*dt)*z+(1+r)*(1+t)*dz-U*dD)/D

    def dot(a, b):
        return a.real*b.real+a.imag*b.imag

    q = 1-dot(R, R)-1.5*dot(U, U)
    slope = -2*dot(R, dR)-3*dot(U, dU)
    if not curvature:
        return q, slope
    ddr, ddt = -.01*dr/(1+n), -.01*dt/(n+1.5)
    ddz = phase*.005*dz
    ddzz = 2*(dz*dz+z*ddz)
    ddD = ((ddr*t+2*dr*dt+r*ddt)*z*z+4*(dr*t+r*dt)*z*dz+r*t*ddzz)
    ddR = (ddr+ddt*z*z+4*dt*z*dz+t*ddzz-R*ddD-2*dR*dD)/D
    ddU = (((ddr*(1+t)+2*dr*dt+(1+r)*ddt)*z+2*(dr*(1+t)+(1+r)*dt)*dz
            +(1+r)*(1+t)*ddz-U*ddD-2*dU*dD)/D)
    return q, slope, -2*(dot(dR, dR)+dot(R, ddR))-3*(dot(dU, dU)+dot(U, ddU))


def balance(G, E, T, watts, *, curvature=False, redistribution=None):
    """Test a Euclidean ball around a finite-kernel equilibrium."""
    q = absorb(np.ones(len(T)), np.zeros(len(T)), T)
    _, slope = film(T)
    I = np.eye(len(T))
    if redistribution is not None:
        G = G @ redistribution
    J = I-watts*G*slope
    B = np.linalg.inv(J)
    # For 0 <= delta <= E = L L.T, delta = L S L.T with ||S|| <= 1.
    L = np.linalg.cholesky(E)
    # The thermal tail acts on the redistributed source. The left
    # factor remains L even when the projected kernel is nonsymmetric.
    right = L.T if redistribution is None else L.T @ redistribution
    norm = lambda A: np.linalg.norm(A, 2)
    scale = watts*norm(B @ L)
    defect = norm(B @ (T-300.-watts*(G @ q)))+scale*norm(right @ q)
    trials = []
    result = dict(defect_K=float(defect), trials=trials)
    for factor in (1.1, 1.5, 2., 4.):
        radius = float(factor*defect)
        if T.min()-radius < 300. or T.max()+radius > 360.:
            break
        limits, variation = [], []
        for x in T:
            _, s, *second = film(iv.mpf([float(x)-radius, float(x)+radius]), iv,
                                 curvature=curvature)
            if second:
                variation.append(radius*float(abs(second[0]).b))
            limits.append([float(s.a), float(s.b)])
        if not np.isfinite(limits).all():
            break
        change = abs(np.asarray(limits)-slope[:, None]).max(axis=1)
        if curvature:
            change = np.minimum(change, variation)
        contraction = (norm(I-B @ J)+watts*norm((B @ G)*change)
                       +scale*norm(right*(abs(slope)+change)))
        trials.append(dict(radius_K=radius, contraction=float(contraction)))
        if defect+contraction*radius < radius:
            return dict(result, radius_K=radius, mean_radius_K=float(radius/np.sqrt(len(T))))
    return dict(result, unresolved="no contracting ball found")


def study(m, modes, rises, *, curvature=False):
    E = remainder(m, modes, odd_x=False)
    G = kernel(m, modes, paired=True)
    profile = G.sum(axis=1)
    rows = []
    for rise in rises:
        row = dict(rise_K=rise)
        rows.append(row)
        try:
            state = solve_mean(G, rise, rise*profile/profile.mean())
            row.update(state)
            row.update(balance(G, E, np.array(state["temperature_K"]), state["incident_W"], curvature=curvature))
        except (ArithmeticError, ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            row["unresolved"] = str(exc)
    return dict(m=m, modes=modes, curvature=curvature, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--m", nargs="+", type=int, default=[2, 4])
    parser.add_argument("--modes", nargs="+", type=int, default=[256, 1024])
    parser.add_argument("--rises", nargs="+", type=float, default=[2., 10., 15., 17.5, 20.])
    parser.add_argument("--curvature", action="store_true")
    args = parser.parse_args()
    for m in args.m:
        for modes in args.modes:
            print(json.dumps(study(m, modes, args.rises, curvature=args.curvature), allow_nan=False), flush=True)
