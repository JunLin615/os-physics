"""Retain corrections to the sampled contact solution below a displacement ulp."""
import argparse
from fractions import Fraction as Q
import json
from math import ulp
from unittest.mock import patch

import numpy as np
from scipy.sparse import diags

from benchmarks.replay_gap import coupon, reference, solve
from os_physics import _sparse, _stops


def _rows(a):
    csr = a.tocsr()
    return [[(j, Q(float(v))) for j, v in zip(csr.indices[p:q], csr.data[p:q])]
            for p, q in zip(csr.indptr, csr.indptr[1:])]


def _apply(rows, x):
    return [sum((v*x[j] for j, v in row), Q(0)) for row in rows]


def _defect(rows, inverse):
    """Exact infinity norms of I-A R and R for dyadic sparse A and dense R."""
    scale = max(float(v).as_integer_ratio()[1] for row in inverse for v in row)
    dense = []
    for row in inverse:
        ratios = [float(v).as_integer_ratio() for v in row]
        dense.append(np.array([p*(scale//q) for p, q in ratios], dtype=object))
    norm = Q(max(sum(abs(row)) for row in dense), scale)
    defect = Q(0)
    for i, row in enumerate(rows):
        unit = max((v.denominator for v in row.values()), default=1)
        # All denominators divide the largest power of two. Products and
        # sums stay Python integers even beyond the machine integer range.
        product = np.zeros(len(rows), dtype=object)
        for j, v in row.items():
            product += (v.numerator*(unit//v.denominator))*dense[j]
        product[i] -= unit*scale
        defect = max(defect, Q(sum(abs(product)), unit*scale))
    return defect, norm


def _crossings(excess, slopes, errors, slope_errors, direction):
    """Bracket the first zero along a fixed active branch, distance in metres."""
    candidates = []
    for i, (d, slope, e, se) in enumerate(zip(excess, slopes, errors, slope_errors)):
        speed = (-direction if d > 0 else direction)*slope
        if speed+se > 0:
            low = (abs(d)-e)/(speed+se)
            high = (abs(d)+e)/(speed-se) if speed > se else None
            candidates.append((i, low, high))
    if not candidates:
        return dict(possible_points=[], lower_m=None, upper_m=None)
    first = min(low for _, low, _ in candidates)
    last = min((high for _, _, high in candidates if high is not None), default=None)
    return dict(possible_points=[i for i, low, _ in candidates if last is None or low <= last],
                lower_m=max(0., float(np.nextafter(float(first), -np.inf))),
                upper_m=None if last is None else float(np.nextafter(float(last), np.inf)))


def _response(rows, normal, springs, excess, inverse, bound, profile):
    # With fixed signs, A du/dg = B_active.T @ (stiffness_active * profile).
    rhs = [Q(0)]*len(rows)
    for row, s, d, p in zip(normal, springs, excess, profile):
        if d > 0:
            for j, v in row:
                rhs[j] += s*v*p
    z = list(map(Q, (inverse @ np.array(rhs, float)).tolist()))
    residual = [r-sum(a*z[j] for j, a in row.items()) for r, row in zip(rhs, rows)]
    slope_radius = bound*max(map(abs, residual))
    slopes = [v-p for v, p in zip(_apply(normal, z), profile)]
    return slopes, slope_radius


def _gap_range(rows, normal, springs, excess, inverse, bound, radius, profiles):
    args = rows, normal, springs, excess, inverse, bound
    slopes, slope_radius = _response(*args, [Q(1)]*len(normal))
    norms = [sum(abs(v) for _, v in row) for row in normal]
    errors = [radius*w for w in norms]
    slope_errors = [slope_radius*w for w in norms]
    result = {key: _crossings(excess, slopes, errors, slope_errors, direction)
              for key, direction in (("decrease", -1), ("increase", 1))}
    if profiles:
        # Over a shared box the worst change at a given point is the
        # one-norm of that point's vector of rebalanced derivatives.
        active = [s if d > 0 else Q(0) for d, s in zip(excess, springs)]

        def resultant(values, uncertainty):
            center = sum(v*s for v, s in zip(values, active))
            error = uncertainty*sum(w*s for w, s in zip(norms, active))
            return [float(np.nextafter(float(center-error), -np.inf)),
                    float(np.nextafter(float(center+error), np.inf))]

        result["compression_N"] = resultant(excess, radius)
        result["sensitivity_N_m"] = [resultant(slopes, slope_radius)]
        speeds = list(map(abs, slopes))
        for profile in profiles:
            response, uncertainty = _response(*args, profile)
            result["sensitivity_N_m"].append(resultant(response, uncertainty))
            speeds = [s+abs(v) for s, v in zip(speeds, response)]
            slope_errors = [e+uncertainty*w for e, w in zip(slope_errors, norms)]
        toward_zero = [-s if d > 0 else s for s, d in zip(speeds, excess)]
        result["box"] = _crossings(excess, toward_zero, errors, slope_errors, 1)
    return result


def _check(bulk, normal, springs, excess, residual, inverse, profiles=()):
    """Prove strict signs at a nearby root of the represented sampled system."""
    rows = [dict(row) for row in bulk]
    for row, spring, d in zip(normal, springs, excess):
        if d > 0:
            for i, a in row:
                for j, b in row:
                    rows[i][j] = rows[i].get(j, Q(0))+a*spring*b
    defect, norm = _defect(rows, inverse)
    report = dict(defect_inf=float(defect), inverse_candidate_inf_m_N=float(norm),
                  strict_signs=False)
    if defect < 1:
        radius = norm*max(map(abs, residual))/(1-defect)
        margins = [abs(d)-radius*sum(abs(v) for _, v in row)
                   for d, row in zip(excess, normal)]
        report.update(displacement_radius_m=float(radius), margin_m=float(min(margins)),
                      strict_signs=min(margins) > 0)
        if report["strict_signs"]:
            report["gap_change"] = _gap_range(rows, normal, springs, excess, inverse,
                                              norm/(1-defect), radius, profiles)
    return report


def refine(k, f, b, stiffness, gap, steps, *, check=False, profiles=()):
    """Undamped Newton corrections with exact residuals on stored operators."""
    if type(steps) is not int or steps < 0:
        raise ValueError("choose nonnegative correction count")
    if any(len(p) != b.shape[0] for p in profiles):
        raise ValueError("one profile value per contact sample required")
    profiles = [list(map(Q, p)) for p in profiles]
    x = list(map(Q, _sparse.factor(k, "detached bar")(f).tolist()))
    bulk, normal, scatter = map(_rows, (k, b, b.T))
    rhs = list(map(Q, f.tolist()))
    springs = list(map(Q, stiffness.tolist()))
    history = []
    for step in range(steps+1):
        excess = [v-Q(gap) for v in _apply(normal, x)]
        active = [i for i, d in enumerate(excess) if d > 0]
        loads = [s*max(d, 0) for s, d in zip(springs, excess)]
        residual = [v-a-c for v, a, c in zip(rhs, _apply(bulk, x), _apply(scatter, loads))]
        history.append(dict(active=active, compression_N=float(sum(loads)),
                            min_abs_excess_m=float(min(map(abs, excess))),
                            residual_inf_N=float(max(map(abs, residual)))))
        if step == steps:
            break
        tangent = k+b.T @ diags(stiffness*np.array([d > 0 for d in excess])) @ b
        dx = _sparse.factor(tangent, "contact tangent")(np.array(residual, float))
        x = [v+Q(float(d)) for v, d in zip(x, dx)]
    rounded = np.array(x, float)
    stored = [v-Q(gap) for v in _apply(normal, list(map(Q, rounded.tolist())))]
    extra = {}
    if check:
        tangent = k+b.T @ diags(stiffness*np.array([d > 0 for d in excess])) @ b
        direct = _sparse.factor(tangent, "final contact tangent")
        inverse = np.column_stack([direct(e) for e in np.eye(len(f))])
        extra["check"] = _check(bulk, normal, springs, excess, residual, inverse, profiles)
    return dict(history=history, **extra, rounded_active=[i for i, d in enumerate(stored) if d > 0],
                projected_active=np.flatnonzero(b @ rounded > gap).tolist())


def audit(offset, steps=4, *, check=False):
    return at_gap(2.4e-6+offset*ulp(2.4e-6), steps, check=check, offset=offset)


def at_gap(gap, steps=4, *, check=True, offset=None, diagnostic=refine, subdivisions=0):
    model = coupon()
    model["anchors"]["right"]["stop"].update(gap_m=gap, subdivisions=subdivisions)
    original = _stops.equilibrium
    row = dict(offset=offset, reference=reference(gap, True), gap_hex=gap.hex())

    def observe(groups, x, cells, edges, k, f, u, t, hint):
        if u.any():
            raise ValueError("expected homogeneous supports")
        b, area, points, patches = _stops._samples(groups, x, cells, edges, len(u))
        (_, _, spring, _, _), = patches
        # Plane in scalar clearance only, no rotation of spring normals.
        profiles = [[2*(Q(float(v))/Q(.01))-1 for v in points[:, axis]] for axis in (1, 2)]
        row.update(diagnostic(t.T @ k @ t, t.T @ f, b @ t, area*spring, gap, steps,
                          check=check, profiles=profiles))
        result = original(groups, x, cells, edges, k, f, u, t, hint)
        row["native"] = dict(active=np.flatnonzero(b @ u > gap).tolist(),
                             compression_N=-result[1][0]["normal_force_N"])
        return result

    with patch.object(_stops, "equilibrium", observe):
        try:
            solve(model)
        except ValueError as exc:
            if not str(exc).startswith("stop equilibrium did not converge"):
                raise
            row["native"] = dict(unresolved=str(exc))
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offsets", type=int, nargs="+", default=[16, 23, 25])
    parser.add_argument("--steps", type=int, default=4)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    print(json.dumps([audit(i, args.steps, check=args.check) for i in args.offsets], allow_nan=False))
