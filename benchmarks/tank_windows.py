"""Require consecutive one-second meter windows to remain ordered without overlap."""
import argparse
import json
from itertools import product

import numpy as np
from scipy.optimize import linprog
from scipy.linalg import block_diag

from .tank_timing import _validate, scenarios


def _epochs(resets, n):
    starts = [0, *resets]
    if (any(type(i) is not int or not 0 < i < n for i in starts[1:])
            or starts != sorted(set(starts))):
        raise ValueError("reset indices must be strictly increasing interior window indices")
    return np.searchsorted(starts, np.arange(n), side="right")-1


def witness(values, delay_s, bias_W, radius, gap_s=2., *, resets=(), jump_W=None):
    """Reset zero before selected readings, preserving one ordered clock."""
    result = common_clock({"meter": values}, delay_s, bias_W, radius, gap_s,
                          resets={"meter": list(resets)}, jump_W=jump_W)
    return None if result is None else result["meter"]


def common_clock(histories, delay_s, bias_W, radius, gap_s, *, resets, jump_W):
    """Minimize one continuous clock's maximum shift with separate meter zeros."""
    return _joint(histories, [delay_s], bias_W, radius, gap_s, resets, jump_W, None)


def paired_clock(histories, delays_s, bias_W, radius, gap_s, *, resets, jump_W, skew_s):
    """Bound each pair of starts while minimizing the largest absolute shift."""
    if len(histories) != 2 or set(delays_s) != set(histories):
        raise ValueError("need two histories with matching delay bounds")
    if not 0 <= skew_s < np.inf:
        raise ValueError("need a finite nonnegative relative clock bound")
    return _joint(histories, [delays_s[key] for key in histories], bias_W, radius,
                  gap_s, resets, jump_W, skew_s)


def _joint(histories, delays, bias_W, radius, gap_s, resets, jump_W, skew_s):
    if not 0 <= gap_s < np.inf:
        raise ValueError("need a finite nonnegative total gap")
    for delay in delays:
        _validate(delay, bias_W, radius, 0.)
    if jump_W is not None and not 0 <= jump_W < np.inf:
        raise ValueError("need a finite nonnegative jump limit")
    if not histories or set(histories) != set(resets):
        raise ValueError("provide one reset list per meter")
    resets = {key: list(indices) for key, indices in resets.items()}
    n = np.size(next(iter(histories.values())))
    data, epochs, blocks, jumps = {}, {}, [], []
    for key, values in histories.items():
        if not n or np.shape(values) != (n,) or not np.all(np.isfinite(values)):
            raise ValueError("need matching nonempty finite power histories")
        data[key] = np.r_[0., values, 0.]
        epochs[key] = _epochs(resets[key], n)
        eye = np.eye(int(epochs[key][-1])+1)
        blocks.append(eye[epochs[key]])
        jumps.append(np.diff(eye, axis=0))
    indicators = block_diag(*blocks)
    count = indicators.shape[1]
    nominal = np.concatenate([d[1:-1] for d in data.values()])
    width = n*len(delays)
    order = -np.diff(np.eye(n), axis=0)
    order = np.vstack((order, -order.sum(axis=0)))
    order = block_diag(*([order]*len(delays)))
    limits = np.r_[radius-nominal, radius+nominal, np.tile(np.r_[np.zeros(n-1), gap_s], len(delays))]
    if skew_s is not None:
        diff = np.hstack((np.eye(n), -np.eye(n)))
        order = np.vstack((order, diff, -diff))
        limits = np.r_[limits, np.full(2*n, skew_s)]
    order = np.pad(order, ((0,0),(0,count)))
    if count > len(data) and jump_W is not None:
        changes = np.pad(block_diag(*jumps), ((0,0),(width,0)))
        order = np.vstack((order, changes, -changes))
        limits = np.r_[limits, np.full(2*len(changes), jump_W)]
    # Monotone shifts put each clock's largest absolute shift at an endpoint.
    endpoint = np.zeros((2*len(delays),width+count+1))
    for i in range(len(delays)):
        endpoint[2*i,i*n], endpoint[2*i+1,(i+1)*n-1] = -1., 1.
    endpoint[:,-1] = -1.
    best, minimum = None, np.inf
    for splits in product(range(n+1), repeat=len(delays)):
        # Each clock can change sign once, at a different reading.
        slopes, bounds = [], []
        for split, delay in zip(splits, delays):
            bounds.extend([(-delay, 0.)]*split+[(0., delay)]*(n-split))
        for j, d in enumerate(data.values()):
            split = splits[j if skew_s is not None else 0]
            slopes.append(np.diag(np.where(np.arange(n) < split, d[1:-1]-d[:-2], d[2:]-d[1:-1])))
        timing = np.vstack(slopes) if skew_s is None else block_diag(*slopes)
        matrix = np.column_stack((timing, indicators))
        bounds.extend([(-bias_W, bias_W)]*count)
        lhs = np.pad(np.vstack((matrix, -matrix, order)), ((0,0),(0,1)))
        result = linprog(np.r_[np.zeros(width+count),1.], np.vstack((lhs, endpoint)),
                         np.r_[limits,np.zeros(len(endpoint))], bounds=bounds+[(0.,max(delays))],
                         options={"primal_feasibility_tolerance": 1e-10})
        if result.status == 2:
            continue
        if not result.success:
            raise RuntimeError(result.message)
        times = result.x[:width].reshape(len(delays), n)
        zeros, bound = result.x[width:-1], result.x[-1]
        if (np.any(np.diff(times, axis=1) < -1e-9) or np.max(abs(times)) > bound+1e-9
                or np.any(times[:,-1]-times[:,0] > gap_s+1e-9)
                or np.any(np.max(abs(times), axis=1) > np.array(delays)+1e-9)
                or np.max(abs(zeros)) > bias_W+1e-9):
            raise RuntimeError("window witness violates clock or bias constraints")
        if skew_s is not None and np.max(abs(times[0]-times[1])) > skew_s+1e-9:
            raise RuntimeError("window witness violates relative clock bound")
        rows = {}
        for j, (key, d) in enumerate(data.items()):
            shifts = times[j if skew_s is not None else 0]
            # Check actual overlaps and jumps separately for each meter.
            mean = ((1-abs(shifts))*d[1:-1]+np.maximum(0., -shifts)*d[:-2]
                    +np.maximum(0., shifts)*d[2:])
            size = int(epochs[key][-1])+1
            z, zeros = zeros[:size], zeros[size:]
            if ((jump_W is not None and np.any(abs(np.diff(z)) > jump_W+1e-9))
                    or np.max(abs(mean+z[epochs[key]])) > radius+1e-9):
                raise RuntimeError("window witness violates meter constraints")
            offsets = (dict(zero_W=float(z[0])) if size == 1
                       else dict(resets=list(resets[key]), zeros_W=z.tolist()))
            rows[key] = dict(shifts_s=shifts.tolist(), **offsets,
                             averages_W=mean.tolist(), required_s=float(bound))
        if bound < minimum:
            best, minimum = rows, bound
        if bound == 0.:
            break
    return best


def study(delay_s=1., bias_W=.1, noise_W=.02, tolerance_W=.06, gap_s=2., runs=1,
          *, total_resets=(), wall_resets=(), jump_W=None, indices=None,
          total_delay_s=None, wall_delay_s=None, shared_clock=False, skew_s=None):
    radius = _validate(delay_s, bias_W, noise_W, tolerance_W)
    settings = {}
    clocks = dict(total=delay_s, wall=delay_s)
    for meter, limit in (("total", total_delay_s), ("wall", wall_delay_s)):
        if limit is not None:
            _validate(limit, bias_W, noise_W, tolerance_W)
            clocks[meter] = limit
            settings["meter_delay_s"] = clocks
    if shared_clock:
        settings["shared_clock"] = True
    if skew_s is not None:
        if shared_clock or not 0 <= skew_s < np.inf:
            raise ValueError("provide a finite nonnegative skew instead of shared_clock")
        settings["skew_s"] = skew_s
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
            histories = {key: record[key+"_delta_W"] for key in clocks}
            if shared_clock:
                pair = common_clock(histories, min(clocks.values()), bias_W, radius, gap_s,
                                    resets=resets, jump_W=jump_W)
            elif skew_s is not None:
                pair = paired_clock(histories, clocks, bias_W, radius, gap_s,
                                    resets=resets, jump_W=jump_W, skew_s=skew_s)
            else:
                pair = {}
                for key, values in histories.items():
                    data = witness(values, clocks[key], bias_W, radius, gap_s,
                                   resets=resets[key], jump_W=jump_W)
                    if data is None:
                        pair = None
                        break
                    pair[key] = data
            if pair is not None:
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
    parser.add_argument("--shared-clock", action="store_true")
    parser.add_argument("--skew-s", type=float, help="bound absolute difference of paired starts")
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
