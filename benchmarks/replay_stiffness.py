"""Check sparsity changes against exact constant-material tetrahedral integrals."""
import argparse
from fractions import Fraction as Q
from itertools import combinations
import inspect
import json
from pathlib import Path
from unittest.mock import patch


from os_physics import solid
from os_physics.project import loads, run


def cross(a, b):
    return [a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3)]


def gradients(vertices):
    x = [[Q(v) for v in xyz] for xyz in vertices]
    a, b, c = [[p-q for p, q in zip(row, x[0])] for row in x[1:]]
    normals = [cross(b, c), cross(c, a), cross(a, b)]
    det = sum(v*w for v, w in zip(a, normals[0]))
    normals.insert(0, [-sum(col) for col in zip(*normals)])
    return abs(det)/6, [[v/det for v in row] for row in normals]


def strain(g, node, axis, vertex):
    if vertex is None:
        x, y, z = g[node]
    elif node < 4:
        x, y, z = [(4*(node == vertex)-1)*v for v in g[node]]
    else:
        i, j = list(combinations(range(4), 2))[node-4]
        x, y, z = [4*((i == vertex)*a+(j == vertex)*b) for a, b in zip(g[j], g[i])]
    return ((x, 0, 0, y, 0, z), (0, y, 0, x, z, 0), (0, 0, z, 0, y, x))[axis]


def exact(model, changes):
    """P2 gradients are affine. Average lambda_i lambda_j = (1+delta_ij)/20."""
    values = dict.fromkeys(changes, Q(0))
    for dofs, material in model["cells"]:
        local = {v: i for i, v in enumerate(dofs)}
        volume, g = gradients([model["nodes"][v//3] for v in dofs[:12:3]])
        d = [[Q(v) for v in row] for row in material]
        quadratic = len(dofs) == 30

        def samples(index):
            return [strain(g, *divmod(local[index], 3), v)
                    for v in (range(4) if quadratic else [None])]

        for i, j in changes:
            if i not in local or j not in local:
                continue
            left, right = samples(i), samples(j)
            if quadratic:
                for batch in (left, right):
                    batch.append(list(map(sum, zip(*batch))))
            total = sum(a*d[k][l]*b for u, v in zip(left, right)
                        for k, a in enumerate(u) if a for l, b in enumerate(v) if b and d[k][l])
            values[i, j] += volume*total/(20 if quadratic else 1)
    return values


def capture(data):
    """Instrument only this serial benchmark. Retain repeated assembly counts."""
    assemble = solid._assemble
    records = []

    def trace(*args, **kwargs):
        x, k, _, _, cells, _ = result = assemble(*args, **kwargs)
        laws = inspect.signature(assemble).bind(*args, **kwargs).arguments.get("stiffness_laws")
        if laws and any(law is not None for law in laws):
            raise ValueError("requires constant elasticity per cell")
        matrix = k.tocoo()
        row = dict(nodes=x.tolist(), cells=[[ids.tolist(), d.tolist()] for ids, _, d, _, _ in cells],
                   entries=sorted(zip(matrix.row.tolist(), matrix.col.tolist(), matrix.data.tolist())))
        records.append(row)
        return result

    with patch.object(solid, "_assemble", trace):
        run(data["case"], data["analysis"])
    if not records or any(row != records[0] for row in records):
        raise ValueError("expected one invariant bulk stiffness per analysis")
    return dict(records[0], calls=len(records), analysis=data["analysis"])


def compare(a, b):
    for key in ("analysis", "nodes", "cells", "calls"):
        if a[key] != b[key]:
            return dict(unresolved="mismatch in "+key)
    old, new = ({(i, j): v for i, j, v in r["entries"]} for r in (a, b))
    changes = sorted(old.keys() ^ new.keys())
    truth = exact(a, changes)
    return dict(calls=a["calls"], stored=len(old), current=len(new),
                exact_zeros=sum(v == 0 for v in truth.values()),
                support_changes=[dict(dofs=[i,j], stored_N_m=old.get((i,j), 0),
                                      current_N_m=new.get((i,j), 0), exact_N_m=str(v))
                                 for (i,j), v in truth.items()])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("--reference", type=Path)
    args = p.parse_args()
    current = capture(loads(args.project.read_text()))
    if args.reference:
        current = compare(loads(args.reference.read_text()), current)
    print(json.dumps(current, allow_nan=False))
