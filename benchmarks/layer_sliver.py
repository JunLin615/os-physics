"""Resolve clipping and determinant changes on the three-slab overlay."""
from fractions import Fraction as Q
from itertools import permutations
import json

import numpy as np

from os_physics import mesh
from os_physics._material_stress import _bary
from os_physics.thermal_overlap import _grid, _pieces
from .layer_stress import case


def determinant(rows):
    """Signed determinant on the represented entries, with no pivot decisions."""
    result = Q()
    for order in permutations(range(4)):
        inversions = sum(i > j for k, i in enumerate(order) for j in order[k+1:])
        value = Q((-1)**inversions)
        for row, j in zip(rows, order):
            value *= Q(row[j])
        result += value
    return result


def leaves(bary, exact):
    identity = np.eye(4, dtype=int)*Q(1) if exact else np.eye(4)
    records = []
    for u, _ in _pieces(identity, bary):
        row = dict(local=u.tolist(), determinant=determinant(u))
        if not exact:
            row["numeric"] = float(np.linalg.det(u))
        records.append(row)
    return records


def study(target=3, *, slabs=3):
    model = case(True)[0]
    source = mesh.solve(**dict(model["source"], shape=[slabs, 1, 1]))
    sx, _, sv, _, size = _grid(source)
    tx, _, _, lo, width = _grid(mesh.solve(**model["target"]))
    unit = (tx-lo[:, None, :])/width[:, None, :]
    inverse = np.linalg.inv(np.concatenate((unit, np.ones((*unit.shape[:2], 1))), axis=2))
    results = []
    coverage = Q()
    for i, xyz in enumerate(sx):
        # Include every source tetrahedron, even when clipping removes it.
        floating = np.column_stack(((xyz-lo[target])/width[target], np.ones(4))) @ inverse[target]
        stored = np.array([_bary(tx[target], tuple(map(Q, x))) for x in xyz])
        rounded = np.vectorize(Q, otypes=[object])(floating)
        reference = leaves(stored, True)
        volume = Q(size[i, 0])*Q(size[i, 1])*Q(size[i, 2])/6
        coverage += volume*sum(abs(r["determinant"]) for r in reference)
        results.append(dict(source=i, source_m3=float(sv[i]), initial=floating.tolist(),
                            rational_initial=stored.tolist(), floating=leaves(floating, False),
                            frozen=leaves(rounded, True), rational=reference))
    target_volume = Q(width[target, 0])*Q(width[target, 1])*Q(width[target, 2])/6
    return dict(target=target, cells=results, coverage_m3=coverage, target_m3=target_volume)


if __name__ == "__main__":
    print(json.dumps(study(), default=str, allow_nan=False))
