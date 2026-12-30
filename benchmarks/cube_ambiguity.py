"""Remaining peak ambiguity after one additional bounded-error volume reading."""
import argparse
import json

from math import isfinite

from benchmarks.cube_peak import study
from benchmarks.cube_probe import HOT, PROBE, heat, series


def interpolate(values, domain, x):
    a, b = domain
    return values[0] if a == b else values[0]+(values[1]-values[0])*(x-a)/(b-a)


def edges(domain, width):
    """Vertices of the ordered-pair square intersected with |u-v| <= width."""
    a, b = domain
    d = min(b-a, width)
    return [(a, a), (b, b), (a, a+d), (a+d, a), (b, b-d), (b-d, b)]


def compare(data, box, error):
    if not isfinite(error) or error < 0:
        raise ValueError("require finite nonnegative absolute error")
    if "unresolved" in data:
        return dict(unresolved=data["unresolved"])
    rows = data["runs"]["outer"]
    if rows[0]["point_m"] != rows[1]["point_m"]:
        return dict(unresolved="no common lower witness point")
    # Peak is convex, so the secant between upper endpoints bounds it above.
    # At one common spatial point the exact temperature is affine in share.
    outer, inner = (data["shares"][k] for k in ("outer", "inner"))
    upper = [r["upper_K"] for r in rows]
    lower = [r["lower_K"] for r in rows]
    n = data["n"]
    responses = [series(heat(w)[0], box, (n, n, n//2)) for w in (0., 1.)]
    a, b = [r["mean_K"] for r in responses]
    radius = sum(r["tail_K"] for r in responses)
    minimum = max(0., abs(a-b)-radius)
    width = 2*error/minimum if minimum else 1.

    def difference(pair):
        x, y = pair
        return interpolate(upper, outer, x)-interpolate(lower, outer, y)

    bound = max(map(difference, edges(outer, width)))
    # Construct two shares guaranteed to fit a single extra reading even
    # at the extreme series errors, using a fixed midpoint as the reading.
    result = dict(box_nm=box, error_K=error, responses=responses,
                  ambiguity_upper_K=bound, ambiguity_lower_K=0.)
    margin = error-max(r["tail_K"] for r in responses)
    if margin <= 0:
        return result
    for x, y in edges(inner, 2*margin/abs(a-b) if a != b else 1.):
        reading = a+(b-a)*(x+y)/2
        residual = max(abs(a+(b-a)*w-reading)+interpolate(
            [r["tail_K"] for r in responses], (0., 1.), w) for w in (x, y))
        if residual > error:
            continue
        gap = -difference((y, x))
        if gap > result["ambiguity_lower_K"]:
            result.update(ambiguity_lower_K=gap, shares=[x, y],
                          common_reading_K=reading, residual_upper_K=residual,
                          first_lower_K=interpolate(lower, outer, x),
                          second_upper_K=interpolate(upper, outer, y))
    return result


def survey(n=64, cells=128, error=.0002):
    data = study(n, cells)
    boxes = dict(original=PROBE, first=HOT, second=((70, 80), (0, 10), (30, 40)))
    return dict(base=data, candidates={k: compare(data, v, error) for k, v in boxes.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=64)
    parser.add_argument("--cells", type=int, default=128)
    parser.add_argument("--error", type=float, default=.0002)
    print(json.dumps(survey(**vars(parser.parse_args())), allow_nan=False))
