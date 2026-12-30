"""Equilibrated and kinematically admissible patches across the coupon width."""
import argparse
from fractions import Fraction as Q
import json

import numpy as np
from numpy.polynomial.legendre import leggauss, legvander

from .guide_airy import (basis, certify, contributions, displacement, face_pair, fit, localize_panels,
                         operators, response, stiffness, strains, stress)


def restriction(n, center, width):
    """Legendre columns P_j(center + width t) on [-1,1], by recurrence."""
    x = np.full((n, n), Q())
    for j in range(n-1):
        x[j+1, j] = Q(j+1, 2*j+1)
        x[j, j+1] = Q(j+1, 2*j+3)
    x *= width
    x[np.diag_indices(n)] += center
    a = np.full_like(x, Q())
    a[0, 0] = Q(1)
    a[:, 1] = x[:, 0]
    for j in range(1, n-1):
        a[:, j+1] = ((2*j+1)*(x @ a[:, j])-j*a[:, j-1])/(j+1)
    return a


def kinematic(p, width, first, second):
    """Integrated Legendre corrections. Transverse primitives vanish at both seams."""
    a = operators(p)[1][:p+1, :p]
    x = a.copy()
    x[0, 0] -= 1
    u = a @ first @ a[:, 1:].T
    v = x @ second @ a[:, 1:].T
    (xx, yy, xy), end = strains(np.stack((u, v), axis=2))
    d = operators(p)[0][:p+1, :p+1]
    return (xx, yy/width, xy+(1/width-1)*(u @ d.T)), end


def static(p, width, bubbles):
    xx, yy, xy = stress(p, [Q()]*(p+1), bubbles)
    return xx, yy*width**2, xy*width


def designs(p, width):
    """Trial selection only. All boundary identities are reimposed exactly."""
    n = p+1
    a = np.asarray(operators(p)[1], float)
    eye = np.eye(n+2)
    w = float(width)
    ax = a[:n, :p]
    right = ax.copy()
    right[0, 0] -= 1
    y = ax[:, 1:]
    dx = np.kron(eye[:n, :p], y)
    dy = np.kron(ax, eye[:n, 1:p])/w
    zero = np.zeros_like(dx)
    primal = np.block([[dx, zero], [zero, 2*np.kron(right, eye[:n, 1:p])/w],
                       [np.sqrt(2)*dy, dx/np.sqrt(2)]])
    trace = np.column_stack((np.kron(ax.sum(axis=0), y), np.zeros((n, p*(p-1)))))
    # Keep only deviations from the X-mean of xx, eliminating the mean analytically.
    x, y = eye[:, :p-1], eye[:, 2:n]
    xx = a @ a @ x
    xx[0] = 0.
    dual = np.vstack((np.kron(xx, y), np.kron(x, a @ a @ y)*w**2/4,
                      -np.kron(a @ x, a @ y)*w/np.sqrt(2)))
    change = -np.kron(xx.sum(axis=0), y[:n])

    def weight(k):
        t = 1/np.sqrt(2*np.arange(k)+1)
        return np.tile(np.kron(t, t), 3)

    z, g = leggauss(4*n)
    return (primal, trace, weight(n)), (dual, change, weight(n+2)), legvander(z, p), g/2


def propose(data, strain, end, dual, bias, slope, width):
    """Solve two small piecewise quadratic problems in floating point."""
    p = len(end)-1
    primal, complementary, v, g = data
    load = float(bias)+float(slope)*v[:, 1]
    u = v @ np.asarray(end, float)
    s = load-v @ np.asarray(dual[0][1:, :p+1].sum(axis=0), float)
    e = [np.asarray(a, float) for a in strain]
    t = [np.asarray(a, float)-np.pad(b, 2*((0, 2),)) for a, b in zip(dual, e)]
    t[0][0] = 0.

    def update(system, residual, start, is_dual):
        matrix, change, weight = system
        field = np.concatenate([a.ravel()*factor for a, factor in zip(residual, (1, 1, np.sqrt(2)))])
        design = weight[:, None]*matrix
        gram = design.T @ design
        force = -design.T @ (weight*field)
        boundary = v @ change
        trial = start
        for _ in range(8):
            sign = np.where(abs(trial) > 1, np.sign(trial), 0.)
            if is_dual:
                curvature = 1-abs(sign)/2
                rhs = u-sign/2
            else:
                curvature = abs(sign)
                rhs = load+sign
            lhs = gram+boundary.T @ ((g*curvature)[:, None]*boundary)
            coeff = np.linalg.solve(lhs, force+boundary.T @ (g*(rhs-curvature*start)))
            trial = start+boundary @ coeff
            if np.array_equal(sign, np.where(abs(trial) > 1, np.sign(trial), 0.)):
                break
        return np.vectorize(Q, otypes=[object])(coeff)

    uv = update(primal, e, u, False).reshape(2, p, p-1)
    bubbles = update(complementary, t, s, True).reshape(p-1, p-1)
    return kinematic(p, width, *uv), static(p, width, bubbles)


def study(p, depth=10, cuts=(Q(1, 2),), *, shared=False, area_depth=None, strips=None, ratios=None):
    if type(p) is not int or p < 2 or type(depth) is not int or depth < 0:
        raise ValueError("order >=2 and nonnegative depth required")
    data = basis(p)
    h = stiffness(p, data)
    edges = [Q(), *map(Q, cuts), Q(1)]
    if any(a >= b for a, b in zip(edges, edges[1:])):
        raise ValueError("strictly increasing interior cuts required")
    if ratios is not None:
        ratios = tuple(face_pair(k) if isinstance(k, (tuple, list)) else face_pair(k)[0]
                       for k in ratios)
        if len(ratios) != len(edges)-1:
            raise ValueError("one positive stiffness ratio per panel required")
        if not shared or area_depth is not None or strips is None:
            raise ValueError("graded springs require shared seams and strip observations only")
    patches = []
    systems = {}
    for left, right in zip(edges, edges[1:]):
        w = right-left
        center = right+left-1
        patches.append((center, w, restriction(p+3, center, w)))
        if w not in systems:
            systems[w] = designs(p, w)
    cases = []
    for bias, slope in ((1, 0), (1, 1), (0, 16), (0, -16)):
        result = response(data, h, bias, slope)
        trace = np.array(result["trace_m"])
        strain, end = strains(displacement(data, trace))
        dual = fit(p, data, h @ trace)
        if ratios is None:
            old = certify(strain, end, dual, bias, slope, depth)["combined_N"]
        gap = Q()
        panels = []
        rows = []
        for center, w, transform in patches:
            r = transform[:p+1, :p+1]
            e = [a @ r.T for a in strain]
            t = [a @ transform.T for a in dual]
            u = r @ end
            b, m = bias+slope*center, slope*w
            rows.append((systems[w], transform, w, e, u, t, b, m))
        if shared:
            from .guide_seams import coupled
            updates = coupled(rows, p, ratios)
        else:
            updates = (propose(system, e, u, t, b, m, w)
                       for system, _, w, e, u, t, b, m in rows)
        for (_, _, w, e, u, t, b, m), ((de, du), dt) in zip(rows, updates, strict=True):
            _, _, _, energy, total, sides = contributions(
                [a+d for a, d in zip(e, de)], u+du, [a+d for a, d in zip(t, dt)], b, m, depth,
                ratio=ratios[len(panels)] if ratios else Q(1))
            panels.append((w, u+du, total, sides))
            gap += w*energy
        if ratios is not None:
            from .guide_stripes import stripes
            cases.append(dict(bias=bias, slope=slope, unit_seed_converged=result["within_target"],
                              twice_gap=gap, strips=stripes(panels, gap, ratios=ratios, **strips)))
            continue
        local = localize_panels(panels, gap, bias == 0, depth)
        combined = [[max(a, c), min(b, d)] for (a, b), (c, d) in zip(old, local)]
        if any(a > b for a, b in combined):
            raise ArithmeticError("disjoint patch and global intervals")
        cases.append(dict(bias=bias, slope=slope, candidate_converged=result["within_target"],
                          old_N=old, patch_N=local, combined_N=combined, twice_gap=gap))
        if area_depth is not None:
            from .guide_area import contact_area
            cases[-1]["area"] = contact_area(panels, gap, area_depth)
        if strips is not None:
            from .guide_stripes import stripes
            cases[-1]["strips"] = stripes(panels, gap, **strips)
    report = dict(order=p, depth=depth, cuts=edges[1:-1], cases=cases)
    if strips is not None:
        report["strips"] = strips
    if ratios is not None:
        report["ratios"] = ratios
    if shared:
        report["shared"] = True
    if area_depth is not None:
        report["area_depth"] = area_depth
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--orders", type=int, nargs="+", default=[8, 12, 16])
    parser.add_argument("--depth", type=int, default=10)
    parser.add_argument("--cuts", type=Q, nargs="*", default=[Q(1, 2)],
                        help="ordered internal width fractions, e.g. 3/8 5/8")
    parser.add_argument("--shared", action="store_true")
    parser.add_argument("--area-depth", type=int)
    args = parser.parse_args()
    print(json.dumps([study(p, args.depth, args.cuts, shared=args.shared, area_depth=args.area_depth) for p in args.orders], default=str, allow_nan=False))
