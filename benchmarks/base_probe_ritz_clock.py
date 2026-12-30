"""Re-optimize sampled delays for fixed-area readings across Ritz spaces and mode counts."""
import argparse
import json

import numpy as np
from scipy.linalg import expm

from os_physics.base_response import _check_count
from .base_probe_ritz import problem


def ticks(times, dt):
    values = np.asarray(times)/dt
    if not np.allclose(values, np.rint(values), rtol=0., atol=1e-8):
        raise ValueError("all knots and windows must lie on the clock grid")
    return np.rint(values).astype(int)


def histories(square, projection, force, times, decay, tau, counts, dt):
    # q, velocity, lag, integrated lag, force and slope for each mode.
    A = np.zeros((len(square), 6, 6))
    A[:, 0, 1] = A[:, 1, 4] = A[:, 3, 2] = A[:, 4, 5] = 1.
    A[:, 1, 0], A[:, 1, 1] = -square, -decay
    A[:, 2, 0], A[:, 2, 2] = 1/tau, -1/tau
    step = expm(A*dt)
    state = np.zeros((len(square), 6))
    knots = ticks(times, dt)
    area = np.zeros((knots[-1]+1, len(counts)))
    for i, (a, b) in enumerate(zip(knots, knots[1:])):
        state[:, 4] = force[i]
        state[:, 5] = (force[i+1]-force[i])/(times[i+1]-times[i])
        for k in range(a+1, b+1):
            state = np.einsum("ijk,ik->ij", step, state)
            area[k] = np.cumsum(projection*state[:, 3])[np.asarray(counts)-1]
    return area


def extrema(values, offsets):
    low, high = int(values.argmin()), int(values.argmax())
    return dict(min_m=float(values[low]), min_offset_s=float(offsets[low]),
                max_m=float(values[high]), max_offset_s=float(offsets[high]))


def study(p, counts=(8, 9), per_ms=10, slopes=(0., 0.)):
    if type(per_ms) is not int or per_ms < 1:
        raise ValueError("positive integer ticks per millisecond required")
    dt = .001/per_ms
    meta, square, projection, force, times, decay, tau = problem(p, (.07, .09, .05, .07), slopes)
    valid, unresolved = [len(square)], []
    for count in counts:
        try:
            _check_count(count, square)
            valid.append(count)
        except ValueError as exc:
            unresolved.append(dict(count=count, unresolved=str(exc)))
    area = histories(square, projection, force, times, decay, tau, valid, dt)
    windows = ticks(meta["windows_s"], dt)
    delay = np.arange(-windows.min(), len(area)-windows.max())
    offsets = dt*delay
    def summarize(means):
        full = means[:, 0]
        trials = []
        for count, values in zip(valid[1:], means.T[1:]):
            trials.append(dict(count=count, predicted=extrema(values, offsets),
                               reduced_minus_full=extrema(values-full, offsets)))
        return dict(full=extrema(full, offsets), trials=trials,
                    nominal_m=float(full[windows.min()]))

    means = [(area[delay+b]-area[delay+a])/((b-a)*dt) for a, b in windows]
    return dict(meta, per_ms=per_ms, offsets_s=[float(offsets[0]), float(offsets[-1])],
                unresolved=unresolved, windows=list(map(summarize, means)),
                second_minus_first=summarize(means[1]-means[0]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degrees", nargs="+", type=int, default=[2, 3, 4, 5])
    parser.add_argument("--counts", nargs="+", type=int, default=[8, 9])
    parser.add_argument("--slopes", nargs=2, type=float, default=[0., 0.])
    parser.add_argument("--per-ms", type=int, default=10)
    args = vars(parser.parse_args())
    for p in args.pop("degrees"):
        print(json.dumps(study(p, **args), allow_nan=False))
