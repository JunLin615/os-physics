"""Bound two filtered readings under shared shift and endpoint-matched clock rates."""
import argparse
import json

import numpy as np

from .base_continuous import interval, trace
from .base_critical import support
from .base_sync import filtered_modes


def bound(knots, signal, offset_s=.001, ppm=2000., depth=10, guard_rad=1e-14, *,
          second=None, include_edges=False, middle_ppm=None, include_axes=False,
          first_ppm=None):
    """Project the clock polytope to two sample times and trace its boundary."""
    if not 0 < ppm < 1e6 or not 0 < offset_s < np.inf:
        raise ValueError("need positive shift and rate ranges and monotone clock")
    # Rate errors x,y,z on [0,6],[6,18],[18,30] ms obey x+2y+2z=0.
    # Intersecting |x|,|y|,|x/2+y| <= 1 gives six normalized vertices.
    xy = np.array([[-1., -.5], [0., -1.], [1., -1.], [1., .5], [0., 1.], [-1., 1.]])
    # Adding a diagonal segment extends the edges at y=±1. On those
    # edges changing x translates both trigger times by the same amount.
    shifts = np.array([-1., -1., 1., 1., 1., -1.])*offset_s
    if middle_ppm is not None:
        a, b = middle_ppm
        if not -ppm <= a < b <= ppm:
            raise ValueError("middle rate interval outside clock limits")
        # At fixed y the extreme shifts use the left and right endpoints
        # of the x interval from |x|<=1 and |x/2+y|<=1.
        left, right = (-ppm, ppm) if first_ppm is None else first_ppm
        if not -ppm <= left < right <= ppm or a < -ppm-right/2 or b > ppm-left/2:
            raise ValueError("need first-rate bounds and feasible middle-rate interval")
        kink = -ppm-left/2
        lower = [a]+([kink] if a < kink < b else [])+[b]
        kink = ppm-right/2
        upper = [b]+([kink] if a < kink < b else [])+[a]
        xy = np.array([(max(left, -2*(ppm+y)), y) for y in lower]
                      + [(min(right, 2*(ppm-y)), y) for y in upper], float)/float(ppm)
        shifts = np.repeat([-offset_s, offset_s], [len(lower), len(upper)])
    elif first_ppm is not None:
        raise ValueError("also specify feasible middle rates")
    ppm = float(ppm)
    rates = np.column_stack((xy, -xy[:, 0]/2-xy[:, 1]))*ppm
    clocks = np.column_stack((shifts, rates))
    times = ([.0065, .0145] + shifts[:, None]
             + 1e-6*rates[:, :2] @ np.array([[.006, .006], [.0005, .0085]]))
    lo, hi = times.min(axis=0), times.max(axis=0)
    channels = (signal, signal if second is None else second)
    axes = [interval(knots, fn, [(a+b)/2], [1.], (b-a)/2, depth, guard_rad)
            for a, b, fn in zip(lo, hi, channels)]
    # At fixed second trigger the objective decreases in the first if
    # its trace does. In that case the extrema are on these six edges.
    tight = axes[0]["decreasing"]
    edges = []
    for i, end in enumerate(times):
        start = times[i-1]
        slopes = (end-start)/2
        limit = (sum(abs(v)*axis["slope_bound"] for v, axis in zip(slopes, axes))
                 if include_axes else None)
        edges.append(interval(knots, signal, (start+end)/2, [1., -1.], 1.,
                              depth, guard_rad, slopes=slopes, channels=channels,
                              narrow_slope=limit))
    report = dict(first_decreasing=tight, vertices_s=times.tolist(), guard_rad=guard_rad,
                  offset_s=offset_s, ppm=ppm, depth=depth)
    for sense, key, opposite in ((1, "maximum", "minimum"), (-1, "minimum", "maximum")):
        i = max(range(len(edges)), key=lambda j: sense*edges[j][key]["witness_rad"])
        row = edges[i][key]
        f = (1+row["offset_s"])/2
        clock = (1-f)*clocks[i-1]+f*clocks[i]
        samples = (1-f)*times[i-1]+f*times[i]
        side = int(sense == 1)
        boundary = sense*max(sense*edge[key]["range_rad"][side] for edge in edges)
        if tight:
            outer = boundary
        else:
            outer = (axes[0][key]["range_rad"][side]
                     - axes[1][opposite]["range_rad"][1-side])
        report[key] = dict(range_rad=sorted([row["range_rad"][1-side], outer]),
                           witness_rad=row["witness_rad"], offset_s=clock[0],
                           rates_ppm=clock[1:].tolist(), samples_s=samples.tolist())
        if include_edges:
            report[key]["edge_outer_rad"] = boundary
        if second is not None:
            independent = np.subtract(axes[0][key]["range_rad"],
                                      axes[1][opposite]["range_rad"][::-1])
            report[key]["independent_range_rad"] = independent.tolist()
            report[key]["independent_samples_s"] = [
                float((lo[j]+hi[j])/2+axes[j][kind]["offset_s"])
                for j, kind in enumerate((key, opposite))]
    if include_axes:
        # Each projected center interval is covered by one chord of the
        # convex clock domain. Its endpoints need not be adjacent vertices.
        for j, axis in enumerate(axes):
            left, right = clocks[times[:, j].argmin()], clocks[times[:, j].argmax()]
            for key in ("minimum", "maximum"):
                row = axis[key]
                f = .5+row.pop("offset_s")/(hi[j]-lo[j])
                clock = (1-f)*left+f*right
                row.update(offset_s=clock[0], rates_ppm=clock[1:].tolist(),
                           sample_s=(1-f)*lo[j]+f*hi[j])
        report["axes"] = axes
        report["narrow_edges"] = [dict(end_vertex=i, panels=edge["narrow_panels"],
                                      allowance_rad=edge["narrow_allowance_rad"])
                                  for i, edge in enumerate(edges) if "narrow_panels" in edge]
    return report


def study(divisions=3, mass_per_s=216.83874299135, **kwargs):
    _, knots, signal = trace(divisions, mass_per_s)
    report = bound(knots, signal, **kwargs)
    structure, weights, times, drive, tau = support(divisions)
    for key in ("minimum", "maximum"):
        row = report[key]
        a, b = filtered_modes(structure, times, drive, row["samples_s"], mass_per_s, weights, tau)
        row["modal_rad"] = float(a-b)
    return dict(divisions=divisions, mass_per_s=mass_per_s, **report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, default=3)
    parser.add_argument("--mass-per-s", type=float, default=216.83874299135)
    parser.add_argument("--offset-s", type=float, default=.001)
    parser.add_argument("--ppm", type=float, default=2000.)
    parser.add_argument("--depth", type=int, default=10)
    parser.add_argument("--guard-rad", type=float, default=1e-14)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
