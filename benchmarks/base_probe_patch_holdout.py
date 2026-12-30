"""Recheck an apparent clock and gain fit on later fixed-patch exposures."""
import argparse
import json

import numpy as np

from .base_probe_ritz import problem
from .base_probe_ritz_time import reference
from .base_probe_sparse_patch import study as sparse


def study(n=4, p=5, count=128, offset=.03707, delay=.03711347445909226,
          gain=.9997819745603486, shifts=(0., .005, .01, .02), tolerance=1e-8, digits=40):
    if (not 0 < gain < np.inf or not 0 <= tolerance < np.inf or digits < 20
            or not np.isfinite([offset, delay, *shifts]).all()):
        raise ValueError("finite offsets, positive gain, nonnegative tolerance and >=20 digits required")
    meta, square, projection, force, times, _, tau = problem(p, (.07, .09, .05, .07), (0., 0.))
    windows = np.asarray(meta["windows_s"])
    rows = []
    kept = []
    samples = []
    for shift in shifts:
        row = dict(shift_s=shift)
        rows.append(row)
        pair = windows+np.array([offset+shift, delay+shift])[:, None, None]
        if pair.min() < times[0] or pair.max() > times[-1]:
            row["unresolved"] = "window outside drive record"
            continue
        samples.extend(pair[1].ravel())
        kept.append(row)
    result = dict(n=n, p=p, count=count, offset_s=offset, delay_s=delay, gain=gain,
                  tolerance_m=tolerance, digits=digits, rows=rows)
    if not kept:
        return dict(result, unresolved="no common coverage")
    q = sparse(n, count, [offset+r["shift_s"] for r in kept], check_cut=True)
    result["cut_check"] = q["cut_check"]
    exact = reference(square, projection, force, times, tau, samples, digits)
    for i, row in enumerate(kept):
        predicted = exact[2*i:2*i+2]
        delta = np.array([float(x*gain-y) for x, y in zip(predicted, q["corrected_m"][i], strict=True)])
        tail = np.array(q["window_bound_m"][i])
        status = ("excluded" if np.any(abs(delta)-tail > tolerance) else
                  "within" if np.all(abs(delta)+tail <= tolerance) else "unresolved")
        row.update(ritz_m=[str(x) for x in predicted], q2_m=q["corrected_m"][i],
                   difference_m=delta.tolist(), tail_m=tail.tolist(), status=status)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=4)
    parser.add_argument("--p", type=int, default=5)
    parser.add_argument("--count", type=int, default=128)
    parser.add_argument("--offset", type=float, default=.03707)
    parser.add_argument("--delay", type=float, default=.03711347445909226)
    parser.add_argument("--gain", type=float, default=.9997819745603486)
    parser.add_argument("--shifts", type=float, nargs="+", default=[0., .005, .01, .02])
    parser.add_argument("--digits", type=int, default=40)
    parser.add_argument("--tolerance", type=float, default=1e-8)
    args = vars(parser.parse_args())
    try:
        result = study(**args)
    except (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError) as exc:
        result = dict(args, unresolved=str(exc))
    print(json.dumps(result, allow_nan=False))
