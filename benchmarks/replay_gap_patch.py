"""Hold each rebalanced P2 coupon trace fixed and independently integrate it."""
import argparse
from fractions import Fraction as Q
from itertools import combinations
from math import inf, nextafter
import json
from unittest.mock import patch

import numpy as np
from scipy.sparse import diags

from benchmarks.replay_gap import coupon, solve
from os_physics import _sparse, _stops
from os_physics.contact_range import contact_moments, contact_range


def area_band(traces, displacement_l2_m, depth):
    """Bound positive area on equal P2 triangles for unit normal projection."""
    if displacement_l2_m < 0:
        raise ValueError("expected nonnegative displacement error")
    # Sum of absolute quadratic shape functions is at most 5/3.
    radius = Q(5, 3)*Q(displacement_l2_m)
    def endpoint(direction, index):
        share = sum(contact_moments(row, direction*radius, depth=depth)["fraction"][index]
                    for row in traces)/len(traces)
        return nextafter(float(share), -direction*inf)
    return [max(0., endpoint(1, 0)), min(1., endpoint(-1, 1))]


def audit(subdivisions, depth=10, *, update=None, signs=(1, 1, 1), shape=(4, 2, 1), verify=None,
          geometry=None):
    if len(signs) != 3 or any(type(x) is not int or abs(x) > 1 for x in signs):
        raise ValueError("expected three profile coefficients in {-1,0,1}")
    model = coupon()
    model["parts"]["bar"]["shape"] = list(shape)
    model["anchors"]["right"]["stop"].update(gap_m=2.3e-6, subdivisions=subdivisions)
    original = _stops.equilibrium
    result = dict(subdivisions=subdivisions, depth=depth)

    def gap(point):
        return Q(2.3e-6)+Q(5.e-8)*(signs[0]+sum(
            s*(2*Q(x)/Q(.01)-1) for s, x in zip(signs[1:], point[1:])))

    def compare(groups, x, cells, edges, k, f, u, t, hint):
        b, area, points, patches = _stops._samples(groups, x, cells, edges, len(u))
        (_, _, spring, _, _), = patches
        gaps = np.array([float(gap(p.tolist())) for p in points])
        stiffness = area*spring
        base, normal = t.T @ k @ t, b @ t
        active = np.ones(len(area), bool)
        for iteration in range(1, 65):
            s = stiffness*active
            direct = _sparse.factor(base+normal.T @ diags(s) @ normal, hint)
            field = t @ direct(t.T @ f+normal.T @ (s*gaps))
            d = b @ field-gaps
            if np.array_equal(active, d > 0):
                break
            active = d > 0
        else:
            result.update(unresolved="no stable sampled sign set")
            return original(groups, x, cells, edges, k, f, u, t, hint)
        result.update(samples=len(area), iterations=iteration,
                      sampled_N=float(stiffness @ d.clip(min=0)),
                      sampled_share=float(area @ active/area.sum()),
                      free_residual_N=float(max(abs(t.T @ (k @ field-f)
                                                    +normal.T @ (stiffness*d.clip(min=0))))))
        mids = {tuple(pair): i+len(x) for i, pair in enumerate(edges)}
        values = [(3*Q(a)+4*Q(b))/5 for a, b, _ in field.reshape(-1, 3).tolist()]
        coords = [list(map(Q, p)) for p in x.tolist()]
        coords.extend([(a+b)/2 for a, b in zip(coords[i], coords[j])] for i, j in edges)
        faces = []
        for tri in groups[0]["faces"]:
            ids = list(sorted(tri))
            nodes = ids+[mids[p] for p in combinations(ids, 2)]
            faces.append(nodes)
        if geometry is not None:
            geometry(k, f, t, x, cells, edges, faces, spring)
        if verify is not None:
            verify(k, f, t, faces, coords, spring)
        if update is not None:
            field, details = update(k, f, t, field, faces, [gap(p) for p in coords], spring)
            result["rebalanced"] = details
            values = [(3*Q(a)+4*Q(b))/5 for a, b, _ in field.reshape(-1, 3).tolist()]
        traces = [[values[i]-gap(coords[i]) for i in nodes] for nodes in faces]
        rows = [contact_moments(trace, 0, depth=depth) for trace in traces]
        error = result.get("rebalanced", {}).get("error", {}).get("displacement_l2_m")
        if error is not None:
            minimum = min(contact_range(row, 0, node_error_m=error)[0] for row in traces)
            result["minimum_excess_m"] = nextafter(float(minimum), -inf)
            result["equilibrium_share"] = area_band(traces, error, depth)
        # Nominal equal-area triangles. Display endpoints rounded to nearest.
        def mean(key, factor):
            return [float(sum(column)*factor/len(rows)) for column in zip(*(r[key] for r in rows))]

        result.update(fixed_N=mean("mean_m", Q(.01)**2*Q(spring)), fixed_share=mean("fraction", 1))
        return original(groups, x, cells, edges, k, f, u, t, hint)

    with patch.object(_stops, "equilibrium", compare):
        solve(model)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--depth", type=int, default=10)
    parser.add_argument("--subdivisions", type=int, nargs="+", default=[0, 1, 2])
    args = parser.parse_args()
    print(json.dumps([audit(n, args.depth) for n in args.subdivisions], allow_nan=False))
