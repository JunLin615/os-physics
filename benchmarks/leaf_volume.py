"""Synthetic planar and one-ulp controls for clipped P1 volume fractions."""
from itertools import product
import json

import numpy as np

from os_physics.thermal_overlap import _fraction
from .layer_sliver import determinant, study


def rectangles():
    # A rectangle in the first two coordinates at constant third coordinate.
    for x, y, z, dx, dy in product(range(1, 5), repeat=5):
        w = 8-x-y-z-dx-dy
        if w < 1:
            continue
        a = np.array([x, y, z, w+dx+dy])/8
        b = np.array([dx, 0, 0, -dx])/8
        c = np.array([0, dy, 0, -dy])/8
        flat = np.array([a, a+b, a+c, a+b+c])
        thin = flat.copy()
        delta = np.spacing(thin[3, 2])
        thin[3, 2] += delta
        thin[3, 3] -= delta
        if thin[3, 3] == flat[3, 3]:
            # Move toward +w instead if its spacing is coarser.
            thin = flat.copy()
            delta = np.spacing(thin[3, 3])
            thin[3, 3] += delta
            thin[3, 2] -= delta
        for order in ([0, 1, 2, 3], [1, 0, 2, 3]):
            yield flat[order], thin[order]


def audit(matrices):
    counts = dict(total=0, zero=0, false_positive=0, missed=0, mismatch=0)
    for u in matrices:
        exact = float(abs(determinant(u)))
        raw = abs(float(np.linalg.det(u)))
        counts["total"] += 1
        counts["zero"] += exact == 0
        counts["false_positive"] += exact == 0 and raw != 0
        counts["missed"] += exact != 0 and raw == 0
        counts["mismatch"] += bool(_fraction(u) != exact)
    return counts


def overlays(n):
    for j in range(12):
        record = study(j, slabs=n)
        if record["coverage_m3"] != record["target_m3"]:
            raise ArithmeticError("rational coverage")
        for cell in record["cells"]:
            yield from (np.asarray(piece["local"]) for piece in cell["floating"])


if __name__ == "__main__":
    print(json.dumps(dict(rectangles=audit(u for pair in rectangles() for u in pair),
                          layers={n: audit(overlays(n)) for n in (3, 6)})))
