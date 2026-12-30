"""Separate Q2 mesh-axis interactions in clock extrema from base_asymmetric JSONL."""
import argparse
from fractions import Fraction
from itertools import combinations, product
import json
from math import inf, isfinite, nextafter
import sys


AXES = "xyz"


def contrast(bounds, coefficients):
    """Outward-rounded interval of an integer contrast of binary64 endpoints."""
    low = high = Fraction()
    for name, c in coefficients.items():
        a, b = bounds[name]
        if not (isfinite(a) and isfinite(b) and a <= b):
            raise ValueError("expected ordered finite bounds")
        if c < 0:
            a, b = b, a
        low += c*Fraction(a)
        high += c*Fraction(b)
    a, b = float(low), float(high)
    return [nextafter(a, -inf) if a > low else a,
            nextafter(b, inf) if b < high else b]


def effects(bounds):
    """Forward mixed differences at the coarse grid and full nonadditivity."""
    result = {}
    for degree in (1, 2, 3):
        for subset in combinations(AXES, degree):
            coefficients = {''.join(t): (-1)**(degree-len(t))
                            for k in range(degree+1) for t in combinations(subset, k)}
            result[''.join(subset)] = contrast(bounds, coefficients)
    # Direct contrast avoids widening through repeated use of the same data.
    result["joint_change"] = contrast(bounds, {"xyz": 1, "": -1})
    result["joint_minus_additive"] = contrast(bounds, {"xyz": 1, "": 2, "x": -1, "y": -1, "z": -1})
    return result


def study(rows):
    """Read a full 2×2×2 design, requiring identical physical clocks and sensors."""
    index = {}
    config = None
    for row in rows:
        cells = tuple(row["cells"])
        if len(cells) != 3 or any(type(i) is not int or i <= 0 for i in cells) or cells in index:
            raise ValueError("need unique positive x,y,z cell counts")
        current = dict(vertices_s=row["vertices_s"],
                       sensors={k: {field: row["sensors"][k][field]
                                    for field in ("requested_m", "active_m", "coverage")}
                                for k in ("first", "second")})
        if config is not None and config != current:
            raise ValueError("clock or sensor geometry changed")
        config = current
        index[cells] = row
    levels = [sorted(set(axis)) for axis in zip(*index)]
    if len(index) != 8 or any(len(axis) != 2 for axis in levels):
        raise ValueError("need all eight meshes at two levels per axis")
    grids = {''.join(k for k, i in zip(AXES, bits) if i):
             index[tuple(axis[i] for axis, i in zip(levels, bits))]
             for bits in product((0, 1), repeat=3)}
    report = {}
    for prefix in ("", "independent_"):
        for key in ("minimum", "maximum"):
            field = prefix+"time_adjusted_rad"
            if any(field not in data[key] for data in grids.values()):
                raise ValueError("require --time-guard-rad on every mesh")
            report[prefix+key] = effects({name: data[key][field] for name, data in grids.items()})
    return dict(cells_by_axis=levels, effects_rad=report, **config)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    print(json.dumps(study(json.loads(line) for line in sys.stdin), allow_nan=False))
