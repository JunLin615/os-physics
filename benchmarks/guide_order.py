"""Plane strain p refinement of the uniformly extended zero-Poisson coupon."""
import argparse
import json

import numpy as np
from numpy.polynomial import Legendre
from scipy.special import roots_jacobi
from numpy.polynomial.legendre import leggauss, legvander

from .guide_pixel_feedback import E, F, K, L, W


def basis(p):
    """Values and derivatives of cardinal polynomials on [-1,1]."""
    if type(p) is not int or p < 1:
        raise ValueError("positive polynomial order required")
    interior = roots_jacobi(p-1, 1, 1)[0] if p > 1 else []
    nodes = np.r_[-1., interior, 1.]
    coefficients = np.linalg.inv(legvander(nodes, p))
    r, w = leggauss(p+1)
    value = legvander(r, p) @ coefficients
    derivative = np.column_stack([Legendre(c).deriv()(r) for c in coefficients.T])
    return nodes, coefficients, r, w, value, derivative


def stiffness(p, data):
    """Assemble the three strain rows directly in physical coordinates."""
    _, _, _, w, a, d = data
    dx = np.kron(d*float(2/L), a)
    dy = np.kron(a, d*float(2/W))
    # Omit x displacement at x=0 and y displacement at x=L.
    n = p+1
    q = np.sqrt(float(E*L*W**2/4)*np.kron(w, w))[:, None]
    xx, yy = q*dx[:, n:], q*dy[:, :-n]
    shear = q*np.column_stack((dy[:, n:], dx[:, :-n]))
    h = shear.T @ shear/2
    m = p*n
    h[:m, :m] += xx.T @ xx
    h[m:, m:] += yy.T @ yy
    end = np.arange(m-n, m)
    inner = np.r_[0:m-n, m:2*m]
    coupling = h[np.ix_(inner, end)]
    return h[np.ix_(end, end)]-coupling.T @ np.linalg.solve(h[np.ix_(inner, inner)], coupling)


def contact(data, u):
    """Split both gap polynomials and integrate the active subintervals."""
    _, coeff, r, w, _, _ = data
    gap = float(F*L/(E*W**2))
    force = np.zeros_like(u)
    tangent = np.zeros((len(u), len(u)))
    faces = []
    for sign in (1, -1):
        excess = sign*u-gap
        poly = Legendre(coeff @ excess)
        cuts = [-1., *(z.real for z in poly.roots() if not z.imag and -1 < z.real < 1), 1.]
        cuts.sort()
        total = fraction = 0.
        for left, right in zip(cuts, cuts[1:]):
            half, mid = (right-left)/2, (right+left)/2
            if not half or poly(mid) <= 0:
                continue
            b = legvander(mid+half*r, len(u)-1) @ coeff
            measure = float(K*W**2/2)*half*w
            push = measure*(b @ excess)
            total += float(push.sum())
            fraction += float(half)
            force += sign*(b.T @ push)
            tangent += b.T @ (measure[:, None]*b)
        faces.append(dict(force_N=total, fraction=fraction, roots=len(cuts)-2))
    return force, tangent, faces


def response(data, h, bias, slope):
    _, _, r, w, a, _ = data
    load = float(F/2)*a.T @ (w*(bias+slope*r))
    u = np.linalg.solve(h, load)
    history = []
    for step in range(13):
        push, tangent, faces = contact(data, u)
        defect = h @ u+push-load
        error = float(max(abs(defect)))
        history.append(dict(residual_N=error, faces=faces))
        if error <= 1e-13 or step == 12:
            break
        u = u-np.linalg.solve(h+tangent, defect)
    return dict(bias=bias, slope=slope, trace_m=u.tolist(), history=history,
                within_target=error <= 1e-13)


def study(p):
    data = basis(p)
    h = stiffness(p, data)
    return dict(order=p, coordinates=2*p*(p+1), cases=[
        response(data, h, a, b) for a, b in ((1, 0), (1, 1), (0, 16), (0, -16))])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--orders", type=int, nargs="+", default=[2, 3, 4, 6, 8, 12, 16])
    args = parser.parse_args()
    print(json.dumps([study(p) for p in args.orders], allow_nan=False))
