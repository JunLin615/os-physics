"""Hold each rebalanced P2 coupon trace fixed and independently integrate it."""
import argparse
from fractions import Fraction as Q
from itertools import combinations
import json
from unittest.mock import patch

import numpy as np
from scipy.sparse import diags

from benchmarks.replay_gap import coupon, solve
from os_physics import _sparse, _stops
from os_physics.contact_range import contact_moments


def audit(subdivisions, depth=10, *, update=None):
    model = coupon()
    model["anchors"]["right"]["stop"].update(gap_m=2.3e-6, subdivisions=subdivisions)
    original = _stops.equilibrium
    result = dict(subdivisions=subdivisions, depth=depth)

    def gap(point):
        return Q(2.3e-6)+Q(5.e-8)*(2*(Q(point[1])+Q(point[2]))/Q(.01)-1)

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
        if update is not None:
            field, details = update(k, f, t, field, faces, [gap(p) for p in coords], spring)
            result["rebalanced"] = details
            values = [(3*Q(a)+4*Q(b))/5 for a, b, _ in field.reshape(-1, 3).tolist()]
        rows = [contact_moments([values[i]-gap(coords[i]) for i in nodes], 0, depth=depth)
                for nodes in faces]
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
