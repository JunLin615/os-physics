"""Independent affine active-set continuation for the synthetic reversing bar."""
import argparse
from math import fsum, sqrt
import json

import numpy as np

from benchmarks.stop_coupled import case
from os_physics import solid, _stops


def path(free, influence, stiffness):
    """Follow q=(t-4.375)^2 from detached toward peak, free excess in m."""
    active = np.zeros(len(free), bool)
    # Expansion is uniform along x, projected curvature -48 nm/s².
    rhs = np.column_stack((free, np.full_like(free, -24.e-9)))
    identity = np.eye(len(free))
    upper = np.inf
    rows = []
    seen = set()
    while active.tobytes() not in seen:
        seen.add(active.tobytes())
        d, slope = np.linalg.solve(identity+influence*(stiffness*active), rhs).T
        # On this coupon all samples advance monotonically toward the peak.
        if np.any(slope >= 0):
            return dict(unresolved="nonmonotone branch", pieces=rows)
        crossings = -d/slope
        lower = max(0., float(np.max(crossings[~active], initial=0.)))
        if lower >= upper:
            return dict(unresolved="unordered events", pieces=rows)
        if active.any():
            # Check signs at both ends to rounding precision. Retain the
            # mismatch in metres instead of interpreting it as a time bound.
            if np.any(crossings[active] < upper):
                mismatch = float(np.max(-(d+upper*slope)[active]))
            else:
                mismatch = 0.
            a, b = sqrt(lower), sqrt(upper)
            average = d+slope*((a*a+a*b+b*b)/3)
            impulse = 2*(b-a)*float(stiffness[active] @ average[active])
            rows.append(dict(offset_s=[a, b], active=np.flatnonzero(active).tolist(),
                             sign_defect_m=mismatch, impulse_N_s=impulse))
        if not lower:
            return dict(pieces=rows, impulse_N_s=fsum(row["impulse_N_s"] for row in rows),
                        max_sign_defect_m=max((r["sign_defect_m"] for r in rows), default=0.))
        active |= crossings == lower
        upper = lower
    return dict(unresolved="repeated mask", pieces=rows)


def exact_order(free, influence, stiffness):
    """Rational rank-one updates on stored condensed inputs. Time integrals use floats."""
    from fractions import Fraction as Q

    h = np.array([[Q(float(x)) for x in row] for row in influence], dtype=object)
    s = [Q(float(x)) for x in stiffness]
    d = np.array([Q(float(x)) for x in free], dtype=object)
    slope = np.full(len(d), Q(-24, 10**9), dtype=object)
    active, remaining = [], set(range(len(d)))
    upper, rows = None, []
    while True:
        if any(v >= 0 for v in slope):
            return dict(unresolved="nonmonotone branch", pieces=rows)
        roots = -d/slope
        lower = max([Q(0)]+[roots[i] for i in remaining])
        if upper is not None:
            if lower >= upper or any(roots[i] < upper for i in active):
                return dict(unresolved="inconsistent branch", pieces=rows)
            a, b = sqrt(lower), sqrt(upper)
            # Adjacent exact roots can map to the same binary64 time.
            width = float(upper-lower)/(a+b)
            # Average q over offset [a,b] is upper - width*(a+2*b)/3.
            outer = sum(s[i]*(d[i]+upper*slope[i]) for i in active)
            rate = sum(s[i]*slope[i] for i in active)
            impulse = 2*width*(float(outer)-float(rate)*width*(a+2*b)/3)
            rows.append(dict(offset_s=[a, b], width_s=width, active=sorted(active),
                             impulse_N_s=impulse))
        if not lower:
            return dict(pieces=rows, impulse_N_s=fsum(r["impulse_N_s"] for r in rows))
        entering = sorted(i for i in remaining if roots[i] == lower)
        for i in entering:
            # h = (I + H D)^-1 H before insertion of spring i.
            pivot = 1+h[i, i]*s[i]
            if pivot <= 0:
                return dict(unresolved="nonpositive pivot", pieces=rows)
            column = h[:, i]*(s[i]/pivot)
            d -= column*d[i]
            slope -= column*slope[i]
            h -= np.outer(column, h[i])
            active.append(i)
            remaining.remove(i)
        upper = lower


def study(layers=1, load_N=.5, corner=(1, 1), exact=False):
    s = case(layers, load_N)["structure"]
    x = np.array(s["nodes_m"])
    loads = np.zeros_like(x)
    node = s["nodes_m"].index([.02, .01*corner[0], .01*corner[1]])
    loads[node, 0] = load_N
    return reequilibrate(s, loads, exact)


def reequilibrate(s, loads, exact=False):
    """Peak state and symmetric reversal on the synthetic P1 coupon."""
    x = np.array(s["nodes_m"])
    material = dict(s["materials"][0])
    law = solid._expansion(material)
    fixed = s["fixed"]+list(dict(s["prescribed_m"]))
    _, k, f, free, _, _ = solid._assemble(
        x, s["tetrahedra"], [material], s["material_ids"], fixed, s["frame"],
        loads_N=loads, delta_K=np.full(len(x), 4.375), alpha_laws=[law])
    b, area, _, _ = _stops._samples(s["stops"], x, s["tetrahedra"], None, len(f))
    normal = b[:, free].toarray()
    bulk = k[free][:, free].toarray()
    stop, = s["stops"]
    excess = normal @ np.linalg.solve(bulk, f[free])-stop["gap_m"]
    influence = normal @ np.linalg.solve(bulk, normal.T)
    return (exact_order if exact else path)(excess, influence, area*stop["stiffness_N_m3"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--layers", nargs="+", type=int, default=[1, 2])
    parser.add_argument("--exact", action="store_true")
    parser.add_argument("--load", type=float, default=.5)
    args = parser.parse_args()
    for n in args.layers:
        for corner in ((0, 0), (0, 1), (1, 0), (1, 1)):
            print(json.dumps(dict(layers=n, corner=corner, **study(n, args.load, corner, args.exact)), allow_nan=False))
