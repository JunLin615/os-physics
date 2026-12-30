"""Spatial clipping of time-uniform inner and outer tests on affine P1 contact."""
import argparse
import json

import numpy as np

from os_physics.pair_impulse import _controls


def clip(rows):
    """Barycentric first moments of a polygon as fractions of parent area."""
    poly = list(np.eye(3))
    for row in rows:
        if min(row) >= 0:
            continue
        if max(row) <= 0:
            return np.zeros(3)
        points = []
        a = poly[-1]
        x = a @ row
        for b in poly:
            y = b @ row
            if (x < 0 < y) or (x > 0 > y):
                points.append((x*b-y*a)/(x-y))
            if y >= 0:
                points.append(b)
            a, x = b, y
        if len(points) < 3:
            return np.zeros(3)
        poly = points
    total = np.zeros(3)
    for a, b in zip(poly[1:-1], poly[2:]):
        total += abs(np.linalg.det([poly[0], a, b]))*(poly[0]+a+b)/3
    return total


def controls(a, b, shoe_ref, plate_ref):
    """Each pressure numerator and barycentric numerator is affine in shoe N."""
    bary, pressure, delta = [], [], []
    for point, ref in zip(a.transpose(1, 0, 2), shoe_ref):
        c = _controls(b-point[:, None], plate_ref-ref, 0.)
        bary.append(c[:3])
        pressure.append(c[4])
        delta.append((plate_ref-ref).T @ np.array(c[:3]))
    return np.asarray(bary), np.asarray(pressure), np.asarray(delta)


def piece(a, b, shoe_ref, plate_ref, limit):
    bary, pressure, delta = controls(a, b, shoe_ref, plate_ref)
    den = bary.sum(axis=1)
    if den.min() <= 0:
        raise ArithmeticError("check chart orientation or use more time panels")
    # A fixed direction gives a linear lower bound on the norm. The upper
    # interpolant uses convexity in both time weights and shoe barycentrics.
    axis = delta.mean(axis=(0, 2))
    length = np.linalg.norm(axis)
    if length:
        axis = axis/length
    projected = np.einsum("ijk,j->ik", delta, axis)-limit*den
    magnitude = np.linalg.norm(delta, axis=1)-limit*den
    result = []
    for inner, op, offset in ((True, np.min, projected), (False, np.max, magnitude)):
        rows = op(bary, axis=2).T
        push, distance = op(pressure, axis=1), op(offset, axis=1)
        if max(push) <= 0 or max(distance) <= 0:
            result.append([0., 0.])
            continue
        weights = clip([*rows, push, distance])
        # On an inner polygon contact holds throughout the panel and
        # the mean pressure numerator is exact. The outer polygon needs
        # the positive envelope, including times with no contact.
        load = (pressure.mean(axis=1)/den.max() if inner else push/den.min())
        result.append([weights.sum(), max(0., weights @ load)])
    return np.array(result).T


def bound(shoe, platen, yz, faces, duration, stiffness, limit, panels):
    if type(panels) is not int or panels <= 0 or min(duration, stiffness, limit) <= 0:
        raise ValueError("positive panels, duration, stiffness and offset limit required")
    result = np.zeros((2, 2))
    for i in range(panels):
        t = np.array([i, i+1])[:, None, None]/panels
        s, p = [(1-t)*x[0]+t*x[1] for x in (shoe, platen)]
        for left in faces:
            ref = yz[left]
            area = .5*abs(np.linalg.det(ref[1:]-ref[0]))
            for right in faces:
                result += area*piece(s[:, left], p[:, right], ref, yz[right], limit)
    return result*(duration/panels)*np.array([[1.], [stiffness]])


def study(rows, panels):
    first = rows[0]
    yz, faces = np.array(first["yz_m"]), np.array(first["local_faces"])
    result = []
    for a, b in zip(rows, rows[1:]):
        shoe, plate = [np.array([r["partner"][key] for r in (a, b)])
                       for key in ("shoe_xyz_m", "platen_xyz_m")]
        result.append(bound(shoe, plate, yz, faces, .002/(len(rows)-1),
                            first["partner"]["kn_Pa_m"], first["pair_limit_m"], panels))
    total = np.sum(result, axis=0)
    return dict(panels=panels, above_m2_s=total[0].tolist(), above_N_s=total[1].tolist(),
                spans_N_s=[x[1].tolist() for x in result])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("history")
    parser.add_argument("--panels", type=int, default=16)
    args = parser.parse_args()
    with open(args.history) as f:
        print(json.dumps(study(json.load(f), args.panels), allow_nan=False))
