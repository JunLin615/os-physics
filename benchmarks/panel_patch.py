"""A shielded rectangular bead on part of the panel depth, fixed bead and wire."""
import argparse
import json

import numpy as np

from os_physics.project import run
from .panel_readout import admittance, check
from .panel_alarm import _target
from .panel_bead import request
from .panel_robin import STRIP
from .panel_transform import invert


def cut(n, span):
    """Moments of the patch indicator in orthonormal Neumann cosines."""
    lo, hi = span
    if type(n) is not int or n < 1 or not 0 <= lo < hi <= 1:
        raise ValueError("give a positive count and increasing unit-interval limits")
    j = np.arange(n)
    scale = np.where(j == 0, 1., np.sqrt(2.))
    def moment(k):
        return hi*np.sinc(hi*k)-lo*np.sinc(lo*k)
    return .5*np.outer(scale, scale)*(moment(j[:, None]-j)+moment(j[:, None]+j))


def covered_flux(ny, nz, span):
    """Cosine coefficients of the positive source inside the patch, in W."""
    z = cut(nz, span)[:, 0]
    lo, hi = STRIP
    k = np.pi*np.arange(1, ny)
    def primitive(y):
        return 2*np.sqrt(2.)*((y-.5)*np.sin(k*y)/k+np.cos(k*y)/k**2)
    y = np.r_[(hi-.5)**2-(lo-.5)**2, primitive(hi)-primitive(lo)]
    return np.outer(y, z)


def response(ny, nz, span, limit=128, *, to_bead=0., rejected=0., projector=None,
             contact_W_m2K=10000., depth_contrast=0., wire_J_K=None, lag_s=0.):
    """Laplace step, eliminating the bead and retaining tensor factors."""
    check(wire_J_K, lag_s)
    if ny < 2:
        raise ValueError("retain at least two y modes")
    if not 0 <= contact_W_m2K < np.inf:
        raise ValueError("give finite nonnegative contact coefficient")
    g = contact_W_m2K*1.e-4  # full 10 mm square, before patch restriction
    Y, Z = cut(ny, STRIP), cut(nz, span)
    if not -1 <= depth_contrast <= 1:
        raise ValueError("depth contrast outside [-1,1]")
    # Keep the integrated contact fixed. Convection is blocked on both halves.
    weighted = g*Z
    if depth_contrast:
        lower = cut(nz, (span[0], .5*sum(span)))
        weighted += g*depth_contrast*(2*lower-Z)
    w = np.outer(Y[:, 0], weighted[:, 0])
    exchange = weighted-.1*Z
    j = np.arange(ny)
    square = np.pi**2*(j[:, None]**2+np.arange(nz)**2)
    flux = np.zeros_like(square)
    flux[1::2, 0] = -4*np.sqrt(2.)/(np.pi*j[1::2])**2

    if not (0 <= to_bead <= 1 and 0 <= rejected <= 1 and to_bead+rejected <= 1):
        raise ValueError("give nonnegative fractions with sum at most one")
    patch = covered_flux(ny, nz, span)
    bare_flux = flux.copy()
    flux -= (to_bead+rejected)*patch
    direct = to_bead*patch[0, 0]

    def solve(s):
        u = np.sqrt(square+10*s)
        t = np.tanh(u)
        plate = .1+.1*u*(u*t+1)/(u+t)
        lead = (.02-.02**2/(.04+.002*s) if wire_J_K is None
                else admittance(s, wire_J_K))
        bead = w[0, 0]+.00205*s+lead
        field = flux/plate
        for _ in range(limit):
            p = (direct+np.sum(w*field))/bead
            residual = flux-plate*field-Y @ field @ exchange+p*w
            if np.linalg.norm(residual) < 1e-13:
                if projector is not None:
                    return projector(u, field-bare_flux/plate)/s
                return p/s/(1+lag_s*s)
            field += residual/plate
        raise ArithmeticError(f"unresolved patch iteration at s={s}")

    return solve


def compare(ny, nz, span, order=20):
    f = response(ny, nz, span)
    switch = invert(f, .1, order)
    return dict(ny=ny, nz=nz, depth=span, order=order,
                switch_K=switch, final_K=invert(f, .2, order)-switch)


def registered(n, depth, span, *, mirror_depth=False):
    lo, hi = span
    if not 0 <= lo < hi <= 1:
        raise ValueError("check depth limits")
    data = request(n, 1e4, .01, True, 1000., .002)
    knots = 1-np.linspace(1., 0., n+1)**2
    data["rebuilt"]["text"] = _target(n, True, shape=[n, depth, n],
                                       axis_fractions=dict(x=knots.tolist()), mirror_depth=mirror_depth)
    for point in data["pulse"]["sensor"]["nodes_m"]:
        point[2] = .01*lo+point[2]*(hi-lo)
    return data


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--span", type=float, nargs=2, default=[0., .5])
    p.add_argument("--ny", type=int, nargs="*", default=[16, 32])
    p.add_argument("--nz", type=int, nargs="+", default=[1, 8, 16])
    p.add_argument("--order", type=int, default=20)
    p.add_argument("--registered", type=int, nargs="*", default=[])
    p.add_argument("--depth", type=int, nargs="+", default=[1, 2])
    a = p.parse_args()
    for ny in a.ny:
        for nz in a.nz:
            print(json.dumps(compare(ny, nz, a.span, a.order), allow_nan=False), flush=True)
    for n in a.registered:
        for depth in a.depth:
            out = run(registered(n, depth, a.span), "import_loads")
            row = dict(n=n, layers=depth, depth=a.span)
            for name, series in out["loaded"].items():
                on, off = series["observation"]
                row[name] = dict(switch_K=on["end_K"]-300, final_K=off["end_K"]-300,
                                 hot_s=np.add(on["alarm"]["duration_s"],
                                              off["alarm"]["duration_s"]).tolist())
            print(json.dumps(row, allow_nan=False), flush=True)
