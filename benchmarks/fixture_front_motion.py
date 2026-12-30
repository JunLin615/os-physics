"""Bound shoe area that changes contact state during a stored pulse interval."""
import argparse
import json

import numpy as np

from benchmarks.fixture_pressure import _children, _controls
from benchmarks.fixture_transfer import SIZE


def swept(path, dt, depth):
    """Measure points with both positive and nonpositive penetration, counting each once."""
    start, end, rate = (np.asarray(path[k], float) for k in ("start_nm", "end_nm", "rate_nm_s"))
    p = (len(start)-1)//2 if start.ndim == 2 else 0
    if (not p or any(x.shape != (2*p+1, 4*p+1) or not np.isfinite(x).all()
                     for x in (start, end, rate)) or not 0 < dt < np.inf
            or type(depth) is not int or depth < 0):
        raise ValueError("require registered finite P2 fields, positive dt and nonnegative depth")
    controls = np.stack([_controls(g) for g in (start, start+.5*dt*rate, end)])
    scale = SIZE[0]*SIZE[1]/(10*controls.shape[1])
    children = _children()
    lower = 0.
    for level in range(depth+1):
        lo, hi = controls.min(axis=(2, 3)), controls.max(axis=(2, 3))
        # Bound each spatial coefficient over continuous time by its
        # endpoint and interior extremum, avoiding false positives from
        # the middle Bernstein control of a concave function.
        a, b, c = controls
        denominator = a-2*b+c
        vertex = np.divide(a-b, denominator, out=np.zeros_like(a), where=denominator != 0)
        vertex = np.clip(vertex, 0., 1.)
        extreme = (1-vertex)**2*a+2*(1-vertex)*vertex*b+vertex**2*c
        minimum = np.minimum(np.minimum(lo[0], lo[2]), extreme.min(axis=(1, 2)))
        maximum = np.maximum(np.maximum(hi[0], hi[2]), extreme.max(axis=(1, 2)))
        possible = (minimum <= 0) & (maximum > 0)
        # For a lower witness all six controls must have the required
        # sign at ONE time. Try endpoints, midpoint and centroid extremum.
        divisor = denominator.sum(axis=(1, 2), keepdims=True)
        s = np.divide((a-b).sum(axis=(1, 2), keepdims=True), divisor,
                      out=np.zeros_like(divisor), where=divisor != 0)
        s = np.clip(s, 0., 1.)
        witness = (1-s)**2*a+2*(1-s)*s*b+s**2*c
        midpoint = .25*(a+2*b+c)
        positive = (lo[0] > 0) | (lo[2] > 0)
        open_ = (hi[0] <= 0) | (hi[2] <= 0)
        for point in (midpoint, witness):
            positive |= point.min(axis=(1, 2)) > 0
            open_ |= point.max(axis=(1, 2)) <= 0
        proven = positive & open_
        lower += scale*proven.sum()
        mixed = possible & ~proven
        if level == depth or not mixed.any():
            return dict(lower_m2=lower, upper_m2=lower+scale*mixed.sum(),
                        unresolved_triangles=int(mixed.sum()), depth=level)
        controls = (children @ controls[:, mixed, None] @ children.transpose(0, 2, 1)).reshape(3, -1, 3, 3)
        scale *= .25


def study(run, depth=6):
    if "unresolved" in run:
        return dict(unresolved=run["unresolved"])
    rows = {}
    for key, row in run["rows"].items():
        steps = 2*row["pulse_steps"]
        if [x["step"] for x in row["history"]] != list(range(1, steps+1)):
            raise ValueError("require complete pair of pulse phases")
        dt = row["duration_s"]/steps
        paths = []
        previous = None
        for record in row["history"]:
            if len(record.get("front_paths", [])) != 2:
                raise ValueError("rerun pulse exposure to record paired shoe paths")
            current = record["front_paths"]
            for i, field in enumerate(current):
                if previous is not None and not np.array_equal(previous[i]["end_nm"], field["start_nm"]):
                    raise ValueError("discontinuous shoe history")
            if not paths and not np.array_equal(current[0]["start_nm"], current[1]["start_nm"]):
                raise ValueError("expected the same initial penetration")
            previous = current
            paths.append(dict(step=record["step"], **{
                label: swept(path, dt, depth)
                for label, path in zip(("baseline", "perturbed"), record["front_paths"])}))
        rows[key] = dict(step_s=dt, intervals=paths)
    return dict(axis=run["axis"], counts=run["counts"], front_depth=run["depth"],
                area_depth=depth, rows=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("file", type=argparse.FileType())
    p.add_argument("--depth", type=int, default=6)
    a = p.parse_args()
    with a.file as stream:
        print(json.dumps(study(json.load(stream), a.depth), allow_nan=False))
