"""Require consecutive one-second meter windows to remain ordered without overlap."""
import argparse
import json

import numpy as np
from scipy.optimize import linprog

from .tank_timing import _validate, scenarios


def witness(values, delay_s, bias_W, radius, gap_s=2.):
    """One meter, one fixed zero, with nondecreasing shifts over a full record."""
    if not 0 <= gap_s < np.inf:
        raise ValueError("need a finite nonnegative total gap")
    data = np.r_[0., values, 0.]
    nominal = data[1:-1]
    n = len(nominal)
    order = -np.diff(np.eye(n), axis=0)
    order = np.column_stack((order, np.zeros(n-1)))
    order = np.vstack((order, -order.sum(axis=0)))
    limits = np.r_[radius-nominal, radius+nominal, np.zeros(n-1), gap_s]
    # Minimize the maximum endpoint offset. Monotonicity puts every
    # interior offset between these two bounds.
    endpoint = np.zeros((2,n+2))
    endpoint[0,0], endpoint[1,n-1], endpoint[:,-1] = -1., 1., -1.
    best = None
    for split in range(n+1):
        # Nonpositive shifts precede nonnegative shifts. On each side of
        # zero a one-second box average is affine in the signed shift.
        slopes = np.where(np.arange(n) < split, nominal-data[:-2], data[2:]-nominal)
        matrix = np.column_stack((np.diag(slopes), np.ones(n)))
        bounds = [(-delay_s, 0.)]*split+[(0., delay_s)]*(n-split)+[(-bias_W, bias_W)]
        lhs = np.pad(np.vstack((matrix, -matrix, order)), ((0,0),(0,1)))
        result = linprog(np.r_[np.zeros(n+1),1.], np.vstack((lhs, endpoint)),
                         np.r_[limits,0.,0.], bounds=bounds+[(0.,delay_s)],
                         options={"primal_feasibility_tolerance": 1e-10})
        if result.status == 2:
            continue
        if not result.success:
            raise RuntimeError(result.message)
        shifts, zero, bound = result.x[:-2], result.x[-2], result.x[-1]
        # Check each actual overlap independently of the split.
        mean = ((1-abs(shifts))*nominal+np.maximum(0., -shifts)*data[:-2]
                +np.maximum(0., shifts)*data[2:])
        if (np.any(np.diff(shifts) < -1e-9) or np.max(abs(shifts)) > bound+1e-9
                or shifts[-1]-shifts[0] > gap_s+1e-9
                or abs(zero) > bias_W+1e-9 or np.max(abs(mean+zero)) > radius+1e-9):
            raise RuntimeError("window witness violates constraints")
        if best is None or bound < best["required_s"]:
            best = dict(shifts_s=shifts.tolist(), zero_W=float(zero),
                        averages_W=mean.tolist(), required_s=float(bound))
        if bound == 0.:
            break
    return best


def study(delay_s=1., bias_W=.1, noise_W=.02, tolerance_W=.06, gap_s=2., runs=1):
    radius = _validate(delay_s, bias_W, noise_W, tolerance_W)
    _, _, records = scenarios(runs)
    missed, unresolved = [], []
    for i, record in enumerate(records):
        try:
            pair = {}
            for key in ("total", "wall"):
                data = witness(record[key+"_delta_W"], delay_s, bias_W, radius, gap_s)
                if data is None:
                    break
                pair[key] = data
            else:
                needed = max(v["required_s"] for v in pair.values())
                if runs == 2:
                    pair["excursions"] = record["excursions"]
                missed.append(dict(index=i, export_delta_J=record["export_delta_J"],
                                   required_s=needed, **pair))
        except RuntimeError as exc:
            unresolved.append(dict(index=i, reason=str(exc)))
    return dict(runs=runs, cases=len(records), delay_s=delay_s, gap_s=gap_s,
                bias_W=bias_W, noise_W=noise_W, tolerance_W=tolerance_W,
                missed=missed, unresolved=unresolved,
                first_possible_s=None if unresolved or not missed else min(r["required_s"] for r in missed),
                largest_found_J=max((abs(row["export_delta_J"]) for row in missed), default=0.))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key, value in (("gap-s", 2.), ("delay-s", 1.), ("bias-W", .1), ("noise-W", .02), ("tolerance-W", .06)):
        parser.add_argument("--"+key, type=float, default=value)
    parser.add_argument("--runs", type=int, choices=(1,2), default=1)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
