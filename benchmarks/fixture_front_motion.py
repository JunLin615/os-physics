"""Bound shoe area that changes contact state during a stored pulse interval."""
import argparse
import json

import numpy as np

from benchmarks.fixture_pressure import _children, _controls
from benchmarks.fixture_transfer import SIZE


def _positive(values):
    """Area fraction of a triangle where a linear interpolant is strictly positive."""
    a, b, c = np.sort(values, axis=-1).T
    fraction = np.zeros_like(c, float)
    fraction[a >= 0] = 1.
    fraction[c <= 0] = 0.
    small = (a < 0) & (b <= 0) & (c > 0)
    x, y, z = a[small], b[small], c[small]
    fraction[small] = z/(z-x)*(z/(z-y))
    large = (a < 0) & (b > 0)
    x, y, z = a[large], b[large], c[large]
    fraction[large] = 1.-x/(x-y)*(x/(x-z))
    return fraction


def _clip(controls, extreme, midpoint, witness):
    """Sandwich a quadratic by parallel linear functions on each remaining triangle."""
    vertices = controls.diagonal(axis1=-2, axis2=-1)
    # The six off-diagonal barycentric products sum to at most 2/3.
    defect = controls-.5*(vertices[..., None]+vertices[..., None, :])
    guard = (2/3)*abs(defect).max(axis=(0, 2, 3))[:, None]
    a, _, c = vertices
    v = extreme.diagonal(axis1=-2, axis2=-1)
    # Possible positive area minus always positive area.
    maximum = np.maximum(np.maximum(a, c), v)
    minimum = np.minimum(np.minimum(a, c), v)
    upper = _positive(maximum+guard)-_positive(minimum-guard)
    # Active sets at any two times differ in area by at most their
    # symmetric difference, which itself lies in the swept region.
    high = np.zeros(len(a))
    low = np.ones(len(a))
    for values in (a, c, midpoint.diagonal(axis1=-2, axis2=-1),
                   witness.diagonal(axis1=-2, axis2=-1)):
        high = np.maximum(high, _positive(values-guard))
        low = np.minimum(low, _positive(values+guard))
    return np.maximum(high-low, 0.), upper


def swept(path, dt, depth, *, clip=False):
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
            result = dict(lower_m2=lower, upper_m2=lower+scale*mixed.sum(),
                          unresolved_triangles=int(mixed.sum()), depth=level)
            if clip:
                lo, hi = _clip(controls[:, mixed], extreme[mixed], midpoint[mixed], witness[mixed])
                result.update(clipped_lower_m2=lower+scale*lo.sum(), clipped_upper_m2=lower+scale*hi.sum())
            return result
        controls = (children @ controls[:, mixed, None] @ children.transpose(0, 2, 1)).reshape(3, -1, 3, 3)
        scale *= .25


def _pair(paths, dt, depth, clip, maximum, margin):
    for level in range(depth, maximum+1):
        base, pulse = (swept(path, dt, level, clip=clip) for path in paths)
        result = dict(baseline=base, perturbed=pulse)
        if not clip:
            return result
        lo = pulse["clipped_lower_m2"]-base["clipped_upper_m2"]
        hi = pulse["clipped_upper_m2"]-base["clipped_lower_m2"]
        if any(not 0 <= area["clipped_lower_m2"] <= area["clipped_upper_m2"]
               for area in (base, pulse)):
            return dict(result, unresolved="invalid swept-area interval")
        sign = 1 if lo > margin else -1 if hi < -margin else None
        if sign is not None or level == maximum:
            return dict(result, difference_m2=[lo, hi], sign=sign, final_depth=level)


def tail(path, dt, duration):
    """Restrict the quadratic to the last duration seconds of one accepted step."""
    if not 0 < duration <= dt < np.inf:
        raise ValueError("terminal interval must fit within one step")
    if duration == dt:
        return path
    start, end, rate = (np.asarray(path[k], float) for k in ("start_nm", "end_nm", "rate_nm_s"))
    u = 1-duration/dt
    curvature = end-start-dt*rate
    return dict(start_nm=start+u*(dt*rate+u*curvature), end_nm=end,
                rate_nm_s=rate+(2*u/dt)*curvature)


def study(run, depth=6, *, clip=False, max_depth=None, margin_m2=0., terminal_s=None):
    if max_depth is None:
        max_depth = depth
    if (type(depth) is not int or type(max_depth) is not int or not 0 <= depth <= max_depth
            or not 0 <= margin_m2 < np.inf or not clip and (margin_m2 or max_depth > depth)):
        raise ValueError("paired refinement needs clipping, ordered depths and nonnegative margin")
    if "unresolved" in run:
        return dict(unresolved=run["unresolved"])
    rows = {}
    for key, row in run["rows"].items():
        steps = 2*row["pulse_steps"]
        if [x["step"] for x in row["history"]] != list(range(1, steps+1)):
            raise ValueError("require complete pair of pulse phases")
        dt = row["duration_s"]/steps
        if terminal_s is not None and not 0 < terminal_s <= dt:
            raise ValueError("terminal interval must fit within each last step")
        paths = []
        previous = None
        for record in row["history"]:
            if len(record.get("front_paths", [])) != 2:
                raise ValueError("rerun pulse exposure to record paired shoe paths")
            current = record["front_paths"]
            for i, field in enumerate(current):
                if previous is not None and not np.array_equal(previous[i]["end_nm"], field["start_nm"]):
                    raise ValueError("discontinuous shoe history")
            if previous is None and not np.array_equal(current[0]["start_nm"], current[1]["start_nm"]):
                raise ValueError("expected the same initial penetration")
            previous = current
            span = dt
            if terminal_s is not None:
                if record["step"] != steps:
                    continue
                current = [tail(field, dt, terminal_s) for field in current]
                span = terminal_s
            paths.append(dict(_pair(current, span, depth, clip, max_depth, margin_m2),
                              step=record["step"], start_s=record["step"]*dt-span,
                              end_s=record["step"]*dt))
        rows[key] = dict(step_s=dt, intervals=paths)
    return dict(axis=run["axis"], counts=run["counts"], front_depth=run["depth"],
                area_depth=depth, max_depth=max_depth, margin_m2=margin_m2, rows=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("file", type=argparse.FileType())
    p.add_argument("--depth", type=int, default=6)
    p.add_argument("--clip", action="store_true")
    p.add_argument("--max-depth", type=int)
    p.add_argument("--margin-m2", type=float, default=0.)
    p.add_argument("--terminal-s", type=float)
    a = p.parse_args()
    with a.file as stream:
        result = study(json.load(stream), a.depth, clip=a.clip, max_depth=a.max_depth,
                       margin_m2=a.margin_m2, terminal_s=a.terminal_s)
        print(json.dumps(result, allow_nan=False))
