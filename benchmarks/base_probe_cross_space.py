"""Compare omissions and spatial changes at the same two-pulse coefficients."""
import argparse
import json

import numpy as np

from os_physics.base_response import _check_count
from .base_probe_cross_drive import contributions


def contrast(tail, space):
    """Compare [window, axis, pulse] matrices along the worst combined drive."""
    combined = tail+space
    _, s, right = np.linalg.svd(combined)
    w = int(s[:, 0].argmax())
    direction = right[w, 0]
    return dict(worst_m=float(s[w, 0]), window_index=w, drive_coefficients=direction.tolist(),
                tail_m=(tail[w] @ direction).tolist(), space_m=(space[w] @ direction).tolist(),
                combined_m=(combined[w] @ direction).tolist(),
                tail_worst_m=float(np.linalg.norm(tail, ord=2, axis=(1, 2)).max()))


def study(p=3, enriched=4, angle_deg=90., modulus_Pa=480., limit_m=1e-8, counts=(8, 9)):
    if type(enriched) is not int or type(p) is not int or not 1 <= p < enriched:
        raise ValueError("require increasing positive degrees")
    if not 0 <= limit_m < np.inf:
        raise ValueError("finite nonnegative limit required")
    square, low = contributions(p, angle_deg, modulus_Pa)
    _, high = contributions(enriched, angle_deg, modulus_Pa)
    tails = -np.cumsum(low[::-1], axis=0)[::-1]
    space = -tails[0]-np.cumsum(high[::-1], axis=0)[-1]
    trials, rejected = {}, {}
    for n in range(1, len(square)+1):
        try:
            _check_count(n, square)
        except ValueError as exc:
            rejected[n] = str(exc)
            continue
        trials[n] = contrast(tails[n] if n < len(square) else np.zeros_like(space), space)
    best = min(trials, key=lambda n: trials[n]["worst_m"])
    passing = [n for n, row in trials.items() if row["worst_m"] <= limit_m]
    tail_only = [n for n, row in trials.items() if row["tail_worst_m"] <= limit_m]
    selected = []
    for n in dict.fromkeys([*counts, best, tail_only[0], *passing[:1], len(square)]):
        if type(n) is not int or not 1 <= n <= len(square):
            raise ValueError("invalid mode count")
        if n in rejected:
            selected.append(dict(count=n, unresolved=rejected[n]))
        else:
            selected.append(dict(count=n, **trials[n]))
    return dict(p=p, enriched=enriched, angle_deg=angle_deg, modulus_Pa=modulus_Pa,
                limit_m=limit_m, best_count=best, first_tail_pass=tail_only[0],
                first_combined_pass=passing[0] if passing else None,
                full_minus_enriched_m=space.tolist(), trials=selected)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--p", type=int, default=3)
    parser.add_argument("--enriched", type=int, default=4)
    parser.add_argument("--angle-deg", type=float, default=90.)
    parser.add_argument("--modulus-Pa", type=float, default=480.)
    parser.add_argument("--limit-m", type=float, default=1e-8)
    parser.add_argument("--counts", type=int, nargs="+", default=[8, 9])
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
