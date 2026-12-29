"""Paired integrating meters with unknown constant periods and reset pauses."""
import argparse
from itertools import product
import json

import numpy as np
from scipy.linalg import block_diag
from scipy.optimize import linprog

from .tank_windows import _epochs, scenarios
from .tank_timing import _validate


def _solve(matrix, rhs):
    cost = np.zeros(matrix.shape[1])
    cost[-1] = 1
    fit = linprog(cost, matrix, rhs, bounds=(None, None),
                  options={"primal_feasibility_tolerance": 1e-10})
    if fit.status == 2:
        return None
    if not fit.success:
        raise RuntimeError(fit.message)
    return fit.x


def _pieces(values, delay, epoch, pauses, bias, radius, jump):
    """Unknowns: initial shift, zero offsets times period (J), period excess."""
    n = len(values)
    eye = np.eye(int(epoch[-1])+3)
    offset, excess = eye[0], eye[-1]
    zero = eye[1:-1]
    ticks = np.repeat(np.arange(n+1), 2)[1:-1]
    boundary = offset + ticks[:, None]*excess
    pause = np.repeat(pauses, 2)
    # Every endpoint lies within one bin of its nominal time. Only one
    # transition from early to late is possible among interleaved endpoints.
    d = np.r_[0., values, 0.]
    for split in range(2*n+1):
        sign = np.where(np.arange(2*n) < split, -1., 1.)
        power = d[ticks+(sign > 0)]
        integral = np.diff((power[:, None]*boundary).reshape(n, 2, -1), axis=1)[:, 0]
        base = values + np.diff((power*pause).reshape(n, 2), axis=1)[:, 0]
        rows = [-excess[None, :], -sign[:, None]*boundary, sign[:, None]*boundary]
        limits = [[0.], sign*pause, delay-sign*pause]
        for direction in (-1, 1):
            rows.extend([direction*(integral+zero[epoch])-radius*excess,
                         direction*zero-bias*excess,
                         direction*np.diff(zero, axis=0)-jump*excess])
            limits.extend([radius-direction*base, np.full(len(zero), bias),
                           np.full(len(zero)-1, jump)])
        matrix, rhs = np.vstack(rows), np.concatenate(limits)
        fit = _solve(matrix, rhs)
        if fit is not None:
            yield matrix, rhs, boundary, fit[-1]


def minimum(histories, delays_s, *, resets=(), reset_s=0., skew_s=.66,
            bias_W=.1, radius_W=.08, jump_W=.01):
    """Minimize the larger period excess, bounding skew at both endpoints."""
    if len(histories) != 2 or histories.keys() != delays_s.keys():
        raise ValueError("need two matching histories and delay bounds")
    if not all(0 <= x < np.inf for x in (reset_s, skew_s, jump_W)):
        raise ValueError("invalid timing or jump bounds")
    n = len(next(iter(histories.values())))
    if not n:
        raise ValueError("empty history")
    epoch = _epochs(resets, n)
    pauses = epoch*reset_s
    families = {}
    for key, values in histories.items():
        delay = delays_s[key]
        _validate(delay, bias_W, radius_W, 0.)
        if np.shape(values) != (n,) or not np.isfinite(values).all():
            raise ValueError("need matching finite power histories")
        if pauses[-1] > 2*delay:
            raise ValueError("reset pauses incompatible with endpoint bounds")
        families[key] = list(_pieces(np.asarray(values), delay, epoch, pauses,
                                     bias_W, radius_W, jump_W))
    failed = [key for key, pieces in families.items() if not pieces]
    if failed:
        return dict(excluded_by=failed)

    best = None
    for (a, b, u, lo), (c, d, v, hi) in product(*families.values()):
        if best is not None and max(lo, hi) >= best[-1]:
            continue
        # Pauses cancel in skew because the reset schedule is shared.
        skew = np.hstack((u, -v))
        matrix = np.vstack((block_diag(a, c), skew, -skew))
        upper = np.zeros((2, matrix.shape[1]+1))
        upper[:, -1] = -1
        upper[0, a.shape[1]-1] = upper[1, -2] = 1
        fit = _solve(np.vstack((np.pad(matrix, ((0, 0), (0, 1))), upper)),
                     np.r_[b, d, np.full(4*n, skew_s), 0., 0.])
        if fit is not None and (best is None or fit[-1] < best[-1]):
            best = fit
    if best is None:
        return dict(excluded_by=["joint"])

    rows, clocks = {}, []
    bins = np.arange(n)
    for key, x in zip(histories, np.split(best[:-1], 2)):
        width = 1+x[-1]
        zeros = x[1:-1]/width
        starts = bins*width+pauses+x[0]
        ends = starts+width
        overlaps = np.maximum(0., np.minimum(ends[:, None], bins+1)
                              - np.maximum(starts[:, None], bins))
        mean = overlaps @ histories[key]/width
        clocks.append(np.r_[starts-bins, ends-bins-1])
        if (width < 1-1e-9 or x[-1] > best[-1]+1e-9
                or max(abs(clocks[-1])) > delays_s[key]+1e-9
                or max(abs(zeros)) > bias_W+1e-9 or np.any(abs(np.diff(zeros)) > jump_W+1e-9)
                or max(abs(mean+zeros[epoch])) > radius_W+1e-9):
            raise RuntimeError("failed overlap or clock verification")
        rows[key] = dict(width_s=float(width), zeros_W=zeros.tolist(),
                         starts_s=starts.tolist(), averages_W=mean.tolist())
    if max(abs(clocks[0]-clocks[1])) > skew_s+1e-9:
        raise RuntimeError("failed endpoint skew verification")
    return dict(minimum_period_ppm=float(best[-1]*1e6), witness=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--indices", type=int, nargs="+", default=[0])
    parser.add_argument("--skew-s", type=float, default=.66)
    args = parser.parse_args()
    _, _, records = scenarios(2, indices=args.indices)
    settings = dict(delays_s=dict(total=.8, wall=.15), resets=[1, 5, 6],
                    skew_s=args.skew_s, reset_s=.001)
    rows = []
    for index, record in zip(args.indices, records):
        try:
            result = minimum({k: record[k+"_delta_W"] for k in settings["delays_s"]}, **settings)
        except RuntimeError as exc:
            result = dict(unresolved=str(exc))
        rows.append(dict(index=index, **result))
    print(json.dumps(dict(**settings, rows=rows), allow_nan=False))
