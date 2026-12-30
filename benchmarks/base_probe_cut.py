"""Orientation sensitivity of an unresolved cut through a Ritz eigenspace."""
import argparse
import json

import numpy as np

from os_physics.base_response import _check_count
from .base_probe_ritz import problem, product, trace
from .base_sync import _propagate


def interval(read, response, rank):
    """Extrema of read @ P @ response for rank-r orthogonal projectors P."""
    if not 0 < rank < len(read):
        raise ValueError("require a proper nonempty cut")
    A = np.outer(read, response)
    values = np.linalg.eigvalsh((A+A.T)/2)
    return np.array([values[:rank].sum(), values[-rank:].sum()])


def coefficients(read, response, offset):
    a, b = read
    u, v = response
    # e_j(theta) = c_j + x_j cos(2 theta) + y_j sin(2 theta).
    return np.column_stack((offset+(a*u+b*v)/2, (a*u-b*v)/2, (a*v+b*u)/2))


def joint_doublet(read, response, offset):
    """Minimize the largest absolute error with one common doublet orientation."""
    coeff = coefficients(read, response, offset)
    return minimax(coeff)


def minimax(coeff):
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


def held_range(train, held, limit):
    """Extremize each held curve over the same feasible training directions."""
    if not 0 <= limit < np.inf:
        raise ValueError("finite nonnegative training limit required")
    angles = [0.]
    for c, x, y in train:
        radius = np.hypot(x, y)
        for target in (-limit, limit):
            if radius > 0 and abs(target-c) <= radius:
                shift = np.arccos((target-c)/radius)
                phase = np.arctan2(y, x)
                angles.extend([phase-shift, phase+shift])
    for _, x, y in held:
        phase = np.arctan2(y, x)
        angles.extend([phase, phase+np.pi])
    basis = np.vstack((np.ones(len(angles)), np.cos(angles), np.sin(angles)))
    # Report the guard explicitly. Tangencies remain a floating point diagnostic.
    guard = 32*np.finfo(float).eps*np.max(np.abs(train))
    valid = np.abs(train @ basis).max(axis=0) <= limit+guard
    values = held @ basis[:, valid]
    spans = np.column_stack((values.min(axis=1), values.max(axis=1))) if valid.any() else None
    return dict(limit_m=limit, guard_m=float(guard),
                ranges_m=spans.tolist() if spans is not None else None)


def study(p=3, count=8, delay=None, limit=1e-8, transverse=False):
    if type(p) is not int or p < 1:
        raise ValueError("positive degree required")
    meta, square, read, force, times, decay, tau, modes = problem(
        p, (.07, .09, .05, .07), (0., 0.), return_modes=True)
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

    def means(w, r, f, d, windows):
        area = _propagate(w, r, f, times, windows.ravel(), d, tau, False, integrate=True)
        out = (np.diff(area.reshape(windows.shape))/np.diff(windows))[:, 0]
        return np.r_[out, out[1]-out[0]]

    cluster = square[left:right]

    def evaluate(spans, read=read):
        full = means(square, read, force, decay, spans)
        prior = (means(square[:left], read[:left], force[:, :left], decay[:left], spans)
                 if left else np.zeros(3))
        # Only in this sensitivity experiment collapse the cluster to one oscillator.
        response = np.array([means(np.array([cluster.mean()]), np.ones(1), force[:, j:j+1],
                                   np.array([decay[left:right].mean()]), spans)
                             for j in range(left, right)])
        return full, prior, response

    full, prior, response = evaluate(windows)
    band = np.array([interval(read[left:right], v, count-left) for v in response.T])
    joint = (joint_doublet(read[left:right], response[:, :2], (prior-full)[:2])
             if right-left == 2 else None)
    if delay is not None:
        shifted = windows+delay
        if joint is None or not windows.max() <= shifted.min() or shifted.max() > times[-1]:
            raise ValueError("require doublet and disjoint later windows inside drive")
        target, base, samples = evaluate(shifted)
        coef = coefficients(read[left:right], samples, base-target)
        result = held_range(np.array(joint["coefficients_m"]), coef, limit)
        joint["holdout"] = dict(result, windows_s=shifted.tolist(), coefficients_m=coef.tolist())
    if transverse:
        if joint is None:
            raise ValueError("transverse holdout requires a doublet")
        # Share the eigenspace basis even if the computed doublet is rotated.
        y, _ = trace(p, .07, .09, .07, .09, 0.)
        z, _ = trace(p, .05, .07, .05, .07, 0.)
        side = np.kron([0., 1., 0.], product(np.full(2*p, 2.), y, z)) @ modes
        target, base, samples = evaluate(windows, side)
        coef = coefficients(side[left:right], samples, base-target)
        train = np.array(joint["coefficients_m"])
        result = held_range(train, coef, limit)
        theta = 2*joint["basis_angle_rad"]
        frozen = coef @ [1., np.cos(theta), np.sin(theta)]
        # A separate refit tests whether *any* common direction can work.
        refit = minimax(np.vstack((train, coef[:2])))
        joint["transverse"] = dict(result, coefficients_m=coef.tolist(),
                                   full_m=target.tolist(), frozen_errors_m=frozen.tolist(), refit=refit)
    return dict(p=p, count=count, joint_windows=joint, unresolved="split cluster", before=left, through=right,
                square_per_s2=cluster.tolist(), observables=["first", "second", "second_minus_first"],
                before_minus_full_m=(prior-full).tolist(),
                through_minus_full_m=(prior+read[left:right] @ response-full).tolist(),
                orientation_minus_full_m=(band+(prior-full)[:, None]).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--p", type=int, default=3)
    parser.add_argument("--count", type=int, default=8)
    parser.add_argument("--transverse", action="store_true")
    parser.add_argument("--delay", type=float)
    parser.add_argument("--limit", type=float, default=1e-8)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
