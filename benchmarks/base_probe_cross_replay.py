"""Replay fourth-pulse edge shifts without reassembling or solving for modes."""
import argparse
import hashlib
import json
import sys

import numpy as np
import scipy

from .base_probe_reversal import COUNT, LIMIT, patch_modes
from .base_probe_staggered import CROSS, TAU
from .base_sync import _propagate


def fingerprint(data):
    """Compare ordered binary inputs independently of NPZ container metadata."""
    result = hashlib.sha256()
    for name, values in sorted(data.items()):
        header = json.dumps([name, values.shape, values.dtype.str], separators=(",", ":"))
        result.update(header.encode("utf-8")+b"\n")
        result.update(values.tobytes(order="C"))
    return result.hexdigest()


def prepare(low=5, high=7, count=COUNT, *, resolver=patch_modes):
    data = dict(times=CROSS.times, tau=np.array([TAU]))
    for key, degree, cut in (("retained", low, count), ("full", high, None)):
        square, read, loads = resolver(degree, cut)
        data[key+"_square"] = square[:cut]
        data[key+"_read"] = read[:, :cut]
        data[key+"_force"] = -CROSS.drive @ loads[:, :cut]
        data[key+"_damping"] = 20+.0001*square[:cut]
    return data


def study(data, advances_ns):
    times = data["times"]
    tau = data["tau"][0]
    if not np.array_equal(times, CROSS.times) or tau != TAU:
        raise ValueError("expected the fourth-pulse knots and 5 ms lag")
    windows = CROSS.windows[-1]-np.array(advances_ns, float)[:, None]/1000*1e-6
    if not np.all((windows[:, 0] >= times[0]) & (windows[:, 1] <= times[-1])):
        raise ValueError("gate outside drive")
    reports = []
    counts = []
    for key in ("retained", "full"):
        square, read, force, damping = [data[key+"_"+name]
                                        for name in ("square", "read", "force", "damping")]
        n = len(square)
        if (not n or square.shape != (n,) or read.shape != (2, n)
                or force.shape != (len(times), n) or damping.shape != (n,)
                or not all(a.dtype == np.float64 and np.isfinite(a).all()
                           for a in (square, read, force, damping))
                or not np.all(square > 0) or not np.all(damping >= 0)):
            raise ValueError("invalid modal data")
        counts.append(n)
        areas = [_propagate(square, r, force, times, windows.ravel(), damping,
                            tau, False, integrate=True) for r in read]
        reports.append(np.stack(areas, axis=1).reshape(-1, 2, 2))
    # Subtract the two primitives before taking the gate increment, as
    # in base_probe_cross_margin. The common initial sensor terms cancel.
    result = []
    for shift, (a, b), (opening, closing) in zip(
            advances_ns, windows, reports[0]-reports[1], strict=True):
        delta = (closing-opening)/(b-a)
        norm = np.linalg.norm(closing-opening)/(b-a)
        result.append(dict(advance_ns=shift, edges_s=[a, b], difference_m=delta.tolist(),
                           norm_m=float(norm), within=bool(norm <= LIMIT)))
    return dict(python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__,
                counts=counts, input_sha256=fingerprint(data), limit_m=LIMIT, rows=result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    paths = parser.add_mutually_exclusive_group()
    paths.add_argument("--write")
    paths.add_argument("--read")
    parser.add_argument("--advances-ns", type=float, nargs="+", default=[0., 398., 398.3, 399.])
    args = parser.parse_args()
    if args.read:
        with np.load(args.read, allow_pickle=False) as saved:
            inputs = dict(saved)
    else:
        inputs = prepare()
        if args.write:
            with open(args.write, "xb") as output:
                np.savez(output, **inputs)
    print(json.dumps(study(inputs, args.advances_ns), allow_nan=False))
