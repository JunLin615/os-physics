"""Require consecutive one-second meter windows to remain ordered without overlap."""
import argparse
import json

import numpy as np
from scipy.optimize import linprog

from .tank_timing import _validate, scenarios


def _epochs(resets, n):
    starts = [0, *resets]
    if (any(type(i) is not int or not 0 < i < n for i in starts[1:])
            or starts != sorted(set(starts))):
        raise ValueError("reset indices must be strictly increasing interior window indices")
    return np.searchsorted(starts, np.arange(n), side="right")-1


def witness(values, delay_s, bias_W, radius, gap_s=2., *, resets=(), jump_W=None):
    """Reset zero before selected readings, preserving one ordered clock."""
    if not 0 <= gap_s < np.inf:
        raise ValueError("need a finite nonnegative total gap")
    _validate(delay_s, bias_W, radius, 0.)
    if jump_W is not None and not 0 <= jump_W < np.inf:
        raise ValueError("need a finite nonnegative jump limit")
    if not len(values) or np.ndim(values) != 1 or not np.all(np.isfinite(values)):
        raise ValueError("need a nonempty finite power history")
    data = np.r_[0., values, 0.]
    nominal = data[1:-1]
    n = len(nominal)
    resets = list(resets)
    epochs = _epochs(resets, n)
    count = int(epochs[-1])+1
    indicators = np.eye(count)[epochs]
    order = -np.diff(np.eye(n), axis=0)
    order = np.column_stack((order, np.zeros((n-1, count))))
    order = np.vstack((order, -order.sum(axis=0)))
    limits = np.r_[radius-nominal, radius+nominal, np.zeros(n-1), gap_s]
    if count > 1 and jump_W is not None:
        jumps = np.pad(np.diff(np.eye(count), axis=0), ((0,0),(n,0)))
        order = np.vstack((order, jumps, -jumps))
        limits = np.r_[limits, np.full(2*(count-1), jump_W)]
    # Minimize the maximum endpoint offset. Monotonicity puts every
    # interior offset between these two bounds.
    endpoint = np.zeros((2,n+count+1))
    endpoint[0,0], endpoint[1,n-1], endpoint[:,-1] = -1., 1., -1.
    best = None
    for split in range(n+1):
        # Nonpositive shifts precede nonnegative shifts. On each side of
        # zero a one-second box average is affine in the signed shift.
        slopes = np.where(np.arange(n) < split, nominal-data[:-2], data[2:]-nominal)
        matrix = np.column_stack((np.diag(slopes), indicators))
        bounds = [(-delay_s, 0.)]*split+[(0., delay_s)]*(n-split)+[(-bias_W, bias_W)]*count
        lhs = np.pad(np.vstack((matrix, -matrix, order)), ((0,0),(0,1)))
        result = linprog(np.r_[np.zeros(n+count),1.], np.vstack((lhs, endpoint)),
                         np.r_[limits,0.,0.], bounds=bounds+[(0.,delay_s)],
                         options={"primal_feasibility_tolerance": 1e-10})
        if result.status == 2:
            continue
        if not result.success:
            raise RuntimeError(result.message)
        shifts, zeros, bound = result.x[:n], result.x[n:-1], result.x[-1]
        # Check each actual overlap independently of the split.
        mean = ((1-abs(shifts))*nominal+np.maximum(0., -shifts)*data[:-2]
                +np.maximum(0., shifts)*data[2:])
        if (np.any(np.diff(shifts) < -1e-9) or np.max(abs(shifts)) > bound+1e-9
                or shifts[-1]-shifts[0] > gap_s+1e-9
                or bound > delay_s+1e-9 or np.max(abs(zeros)) > bias_W+1e-9
                or (jump_W is not None and np.any(abs(np.diff(zeros)) > jump_W+1e-9))
                or np.max(abs(mean+zeros[epochs])) > radius+1e-9):
            raise RuntimeError("window witness violates constraints")
        if best is None or bound < best["required_s"]:
            offsets = (dict(zero_W=float(zeros[0])) if count == 1
                       else dict(resets=resets, zeros_W=zeros.tolist()))
            best = dict(shifts_s=shifts.tolist(), **offsets,
                        averages_W=mean.tolist(), required_s=float(bound))
        if bound == 0.:
            break
    return best


def study(delay_s=1., bias_W=.1, noise_W=.02, tolerance_W=.06, gap_s=2., runs=1,
          *, total_resets=(), wall_resets=(), jump_W=None, indices=None,
          total_delay_s=None, wall_delay_s=None):
    radius = _validate(delay_s, bias_W, noise_W, tolerance_W)
    settings = {}
    clocks = dict(total=delay_s, wall=delay_s)
    for meter, limit in (("total", total_delay_s), ("wall", wall_delay_s)):
        if limit is not None:
            _validate(limit, bias_W, noise_W, tolerance_W)
            clocks[meter] = limit
            settings["meter_delay_s"] = clocks
    if indices is not None:
        indices = list(indices)
        settings["indices"] = indices
    _, _, records = scenarios(runs, indices=indices)
    resets = dict(total=list(total_resets), wall=list(wall_resets))
    for meter, cuts in resets.items():
        _epochs(cuts, len(records[0][meter+"_delta_W"]))
    missed, unresolved = [], []
    for i, record in zip(range(len(records)) if indices is None else indices, records):
        try:
            pair = {}
            for key in ("total", "wall"):
                data = witness(record[key+"_delta_W"], clocks[key], bias_W, radius, gap_s,
                               resets=resets[key], jump_W=jump_W)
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
    if any(resets.values()):
        settings.update(resets=resets, jump_W=jump_W)
    return dict(**settings, runs=runs, cases=len(records), delay_s=delay_s, gap_s=gap_s,
                bias_W=bias_W, noise_W=noise_W, tolerance_W=tolerance_W,
                missed=missed, unresolved=unresolved,
                first_possible_s=None if unresolved or not missed else min(r["required_s"] for r in missed),
                largest_found_J=max((abs(row["export_delta_J"]) for row in missed), default=0.))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key, value in (("gap-s", 2.), ("delay-s", 1.), ("bias-W", .1), ("noise-W", .02), ("tolerance-W", .06)):
        parser.add_argument("--"+key, type=float, default=value)
    parser.add_argument("--runs", type=int, choices=(1,2), default=1)
    parser.add_argument("--indices", nargs="+", type=int, help="evaluate only these scenario IDs")
    for meter in ("total", "wall"):
        parser.add_argument("--"+meter+"-delay-s", type=float, help="override this clock bound")
        parser.add_argument("--"+meter+"-resets", nargs="+", type=int, default=[],
                            help="zero-based readings starting a new zero offset")
    parser.add_argument("--jump-w", dest="jump_W", type=float,
                        help="maximum absolute offset change per reset (W)")
    try:
        print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
    except ValueError as exc:
        parser.error(str(exc))
