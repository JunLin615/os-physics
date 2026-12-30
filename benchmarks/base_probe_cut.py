"""Orientation sensitivity of an unresolved cut through a Ritz eigenspace."""
import argparse
import json

import numpy as np

from os_physics.base_response import _check_count
from .base_probe_ritz import problem
from .base_sync import _propagate


def interval(read, response, rank):
    """Extrema of read @ P @ response for rank-r orthogonal projectors P."""
    if not 0 < rank < len(read):
        raise ValueError("require a proper nonempty cut")
    A = np.outer(read, response)
    values = np.linalg.eigvalsh((A+A.T)/2)
    return np.array([values[:rank].sum(), values[-rank:].sum()])


def joint_doublet(read, response, offset):
    """Minimize the largest absolute error with one common doublet orientation."""
    a, b = read
    u, v = response
    # e_j(theta) = c_j + x_j cos(2 theta) + y_j sin(2 theta).
    coeff = np.column_stack((offset+(a*u+b*v)/2, (a*u-b*v)/2, (a*v+b*u)/2))
    signed = np.vstack((coeff, -coeff))
    angles = [0.]
    for i, row in enumerate(signed):
        angles.append(np.arctan2(row[2], row[1])+np.pi)
        for earlier in signed[:i]:
            c, x, y = row-earlier
            radius = np.hypot(x, y)
            if radius > 0 and abs(c) <= radius:
                shift = np.arccos(-c/radius)
                phase = np.arctan2(y, x)
                angles.extend([phase-shift, phase+shift])
    errors = coeff @ np.vstack((np.ones(len(angles)), np.cos(angles), np.sin(angles)))
    worst = np.abs(errors).max(axis=0)
    k = int(worst.argmin())
    return dict(min_max_abs_m=float(worst[k]), errors_m=errors[:, k].tolist(),
                coefficients_m=coeff.tolist(), basis_angle_rad=float(angles[k]/2))


def study(p=3, count=8):
    if type(p) is not int or p < 1:
        raise ValueError("positive degree required")
    meta, square, read, force, times, decay, tau = problem(p, (.07, .09, .05, .07), (0., 0.))
    if type(count) is not int or not 1 <= count < len(square):
        raise ValueError("use an interior mode count")

    def split(n):
        try:
            _check_count(n, square)
        except ValueError:
            return True
        return False

    if not split(count):
        raise ValueError("count does not split a cluster")
    left, right = count-1, count+1
    while left and split(left):
        left -= 1
    while split(right):
        right += 1
    windows = np.array(meta["windows_s"])

    def means(w, r, f, d):
        area = _propagate(w, r, f, times, windows.ravel(), d, tau, False, integrate=True)
        out = (np.diff(area.reshape(windows.shape))/np.diff(windows))[:, 0]
        return np.r_[out, out[1]-out[0]]

    full = means(square, read, force, decay)
    prior = means(square[:left], read[:left], force[:, :left], decay[:left]) if left else np.zeros(3)
    cluster = square[left:right]
    # Only in this sensitivity experiment collapse the cluster to one oscillator.
    response = np.array([means(np.array([cluster.mean()]), np.ones(1), force[:, j:j+1],
                               np.array([decay[left:right].mean()])) for j in range(left, right)])
    band = np.array([interval(read[left:right], v, count-left) for v in response.T])
    joint = (joint_doublet(read[left:right], response[:, :2], (prior-full)[:2])
             if right-left == 2 else None)
    return dict(p=p, count=count, joint_windows=joint, unresolved="split cluster", before=left, through=right,
                square_per_s2=cluster.tolist(), observables=["first", "second", "second_minus_first"],
                before_minus_full_m=(prior-full).tolist(),
                through_minus_full_m=(prior+read[left:right] @ response-full).tolist(),
                orientation_minus_full_m=(band+(prior-full)[:, None]).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--p", type=int, default=3)
    parser.add_argument("--count", type=int, default=8)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
