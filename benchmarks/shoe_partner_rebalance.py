"""Recompute sliding heat sources and equilibrium under full-depth thermal loads."""
import argparse
import json

import numpy as np

from .shoe_partner_feedback import _motion, _fixed_residuals
from .shoe_partner_moments import moments
from .shoe_partner_return import snapshots


def study(rows, *, depth=(8, 8), plane=2, plate_plane=2, consistent=True,
          bins=4, allocation=1, strip_order=6, cuts_m=(1e-5, 2e-5, 3e-5),
          passes=1, tolerance_N=1e-10, tolerance_K=1e-10, capture=None):
    if (type(passes) is not int or passes < 1 or not 0 < tolerance_N < np.inf
            or not 0 < tolerance_K < np.inf):
        raise ValueError("positive pass count and positive finite tolerances required")
    phase = 1-abs(np.linspace(-1., 1., len(rows)))
    if (len(rows) not in (3, 5) or any(
            row["rock_rad"] != (2*f-1)*2e-5 or row["platen"]["E_Pa"] != 7e9
            or row["mu"] != .2 for f, row in zip(phase, rows))):
        raise ValueError("use the original, split or corrected rocking benchmark motion")
    rule = rows[-1]["partner"]["resident"]["reentry"]
    settings = dict(depth=depth, plane=plane, plate_plane=plate_plane, consistent=consistent,
                    bins=bins, allocation=allocation, strip_order=strip_order, cuts_m=cuts_m)
    shoe = moments(depth[0], plane, True)[0]
    plate = moments(depth[1], plate_plane, False)[0]

    def heat(path):
        T, metric, out, residual, n, _, case = snapshots(path, settings)
        means = np.column_stack([T[:, :n] @ shoe.T, T[:, n:] @ plate.T])
        return T, means, dict(work_J=case["work_J"], out_J=out, residual_J=residual,
                              storage_error_J=float(T[-1] @ metric.sum(axis=0)-case["work_J"]),
                              reverse_difference_J=out-case["refined_J"])

    def motion(path, means, tolerance):
        return _motion(phase, None, None, path, tolerance, rule, 1e-5, cell_path_K=means)

    def audit(path, means):
        return _fixed_residuals(path, motion(path, means, np.finfo(float).max))

    T, means, baseline = heat(rows)
    baseline["updated_N"] = audit(rows, means)
    history = []
    for _ in range(passes):
        live = motion(rows, means, tolerance_N)
        new, updated, result = heat(live)
        after = audit(live, updated)
        delta = float(abs(new-T).max())
        balanced = delta <= tolerance_K and max(after) <= tolerance_N
        result.update(update_K=delta, mean_update_K=float(abs(updated-means).max()),
                      fixed_temperature_N=[r["residual_N"][-1] for r in live],
                      updated_N=after, iterations=[r["iterations"] for r in live],
                      force_N=[r["force_N"] for r in live],
                      rotation_rad=[r["platen"]["rotation_rad"] for r in live],
                      pair_exceeded=[r["pair_exceeded"] for r in live], balanced=balanced)
        history.append(result)
        if capture is not None:
            capture.append(live)
        rows, T, means = live, new, updated
        if balanced:
            break
    return dict(inputs=settings, reentry=rule, tolerance_K=tolerance_K, tolerance_N=tolerance_N,
                baseline=baseline, history=history, converged=balanced)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths")
    parser.add_argument("--path", default="corrected")
    parser.add_argument("--depth", type=int, nargs=2, default=(8, 8))
    parser.add_argument("--plane", type=int, default=2)
    parser.add_argument("--plate-plane", type=int, default=2)
    parser.add_argument("--bins", type=int, default=4)
    parser.add_argument("--strip-order", type=int, default=6)
    parser.add_argument("--passes", type=int, default=1)
    parser.add_argument("--allocation", type=int, default=1)
    parser.add_argument("--lumped", dest="consistent", action="store_false")
    parser.add_argument("--save", help="new path for the final mechanical history")
    args = vars(parser.parse_args())
    path = args.pop("save")
    with open(args.pop("paths"), encoding="utf-8") as stream:
        rows = json.load(stream)[args.pop("path")]
    capture = [] if path else None
    result = study(rows, capture=capture, **args)
    if path:
        with open(path, "x", encoding="utf-8") as stream:
            json.dump(capture[-1], stream, allow_nan=False)
    print(json.dumps(result, allow_nan=False))
