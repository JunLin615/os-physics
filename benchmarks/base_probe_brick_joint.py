"""How long can two Q2 models agree in both windows at the same delay?"""
import argparse
import json

import numpy as np

from .base_probe_brick_energy import estimate
from .base_probe_sparse_patch import study


def common(times, values, radius, tolerance):
    """Clip every clock cell by all signed affine window constraints."""
    if not np.isfinite(tolerance) or tolerance < 0:
        raise ValueError("finite nonnegative tolerance required")
    times, values, radius = map(np.asarray, (times, values, radius))
    if (times.ndim != 1 or len(times) < 2 or not np.all(np.diff(times) > 0)
            or values.ndim != 2 or not values.shape[1] or values.shape[0] != len(times)
            or radius.shape != values.shape[1:] or not np.all(radius >= 0)
            or not all(np.isfinite(v).all() for v in (times, values, radius))):
        raise ValueError("need increasing times and finite values with a radius per window")
    slope = np.diff(values, axis=0)

    def clip(limit):
        if np.any(limit < 0):
            return []
        lo, hi = np.zeros(len(slope)), np.ones(len(slope))
        for sign in (-1, 1):
            a, b = sign*slope, limit-sign*values[:-1]
            # a*t <= b. Treat zero slopes and isolated endpoint hits explicitly.
            root = np.divide(b, a, where=a != 0., out=np.zeros_like(a, dtype=float))
            lo = np.maximum(lo, np.where(a < 0., root, 0.).max(axis=1))
            hi = np.minimum(hi, np.where(a > 0., root, 1.).min(axis=1))
            hi[np.any((a == 0.) & (b < 0.), axis=1)] = -1.
        cells = []
        for i in np.flatnonzero(lo <= hi):
            l, r = lo[i], hi[i]
            a = times[i] if l == 0 else times[i]+l*(times[i+1]-times[i])
            b = times[i+1] if r == 1 else times[i]+r*(times[i+1]-times[i])
            if cells and a <= cells[-1][1]:
                cells[-1][1] = float(b)
            else:
                cells.append([float(a), float(b)])
        return cells

    inner, outer = clip(tolerance-radius), clip(tolerance+radius)
    return dict(inner_s=inner, outer_s=outer,
                duration_s=[sum(b-a for a, b in cells) for cells in (inner, outer)])


def compare(base=4, fine=5, count=128, per_ms=100, tolerance=1e-8):
    if base >= fine:
        raise ValueError("increase mesh count")
    rows, fields = [], []
    for n in (base, fine):
        try:
            data = study(n, count, per_ms=per_ms, defect=True)
            assembly = estimate(n)["total_m"]
        except (ValueError, ArithmeticError, RuntimeError, np.linalg.LinAlgError) as exc:
            return dict(count=count, per_ms=per_ms, tolerance_m=tolerance, meshes=rows,
                        failed_n=n, unresolved=str(exc))
        margin = np.array(data["defect"]["total_m"])+assembly+data["interpolation_m"]
        rows.append(dict(n=n, dofs=data["dofs"], defect=data["defect"], assembly_m=assembly,
                         interpolation_m=data["interpolation_m"], margin_m=margin.tolist()))
        fields.append(np.asarray(data["corrected_m"]))
        if n == base:
            times = np.asarray(data["offsets_s"])
        elif not np.array_equal(times, data["offsets_s"]):
            raise ValueError("clock grids differ")
    delta = fields[1]-fields[0]
    radius = np.sum([r["margin_m"] for r in rows], axis=0)
    result = dict(count=count, per_ms=per_ms, tolerance_m=tolerance,
                  delay_s=times[[0, -1]].tolist(), meshes=rows,
                  joint=common(times, delta, radius, tolerance))
    for i, name in enumerate(("first", "second")):
        result[name] = common(times, delta[:, i:i+1], radius[i:i+1], tolerance)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--base", type=int, default=4)
    p.add_argument("--fine", type=int, default=5)
    p.add_argument("--count", type=int, default=128)
    p.add_argument("--per-ms", type=int, default=100)
    p.add_argument("--tolerance", type=float, default=1e-8)
    print(json.dumps(compare(**vars(p.parse_args())), allow_nan=False))
