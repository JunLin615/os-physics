"""Can a fitted bilinear sensor absorb a placement error on held-out gates?"""
import argparse
from itertools import combinations
import json

import numpy as np

from os_physics.area_response import area_basis, normalized_corners
from .registration_absolute import gates, match
from .registration_full import hex_system, integrate, setup


def fit(design, measured):
    """Least squares over the simplex by enumerating all nonempty faces."""
    contrast = design[:, 1:]-design[:, :1]
    singular = np.linalg.svd(contrast, compute_uv=False)
    if np.linalg.matrix_rank(contrast) < 3:
        raise ValueError("training cannot distinguish four normalized corner gains")
    candidates = []
    for count in range(1, 5):
        for face in combinations(range(4), count):
            a, *others = face
            gain = np.zeros(4)
            if others:
                gain[others] = np.linalg.lstsq(
                    design[:, others]-design[:, [a]], measured-design[:, a], rcond=None)[0]
            gain[a] = 1-gain.sum()
            if gain.min() >= 0:
                candidates.append(gain)
    best = min(candidates, key=lambda g: np.linalg.norm(design @ g-measured))
    return best, singular


def operators(n, boxes):
    """One uniform near patch and four basis responses per far patch."""
    def sample(box):
        args = np.asarray(box)*.001, np.linspace(0, .12, 4*n+1), np.linspace(0, .03, n+1)
        return area_basis(*args)

    near, uniform = sample([15., 45., 0., 30.])
    far = [sample(box) for box in boxes]
    xy = np.vstack([near]+[p for p, w in far])
    coords = np.column_stack((xy, np.full(len(xy), .02)))
    k, m, bed, load, probe = hex_system(n, coords)
    z = probe[2*len(coords):]
    start = len(near)
    fixed = uniform.mean(axis=0) @ z[:start]
    pairs = []
    for points, weights in far:
        moving = weights @ z[start:start+len(points)]
        pairs.extend([fixed, row] for row in moving)
        start += len(points)
    return m, k+bed, k, load, np.asarray(pairs)


def compare(values, gains):
    """Axes: layout, placement, corner, time block, gate, drive."""
    truth = values[:, 1].transpose(0, 2, 3, 4, 1) @ gains
    rows = []
    for position, name in enumerate(("nominal", "corrected")):
        basis = values[:, position].transpose(0, 2, 3, 4, 1)
        weights, singular = fit(basis[0, 0].reshape(-1, 4), truth[0, 0].ravel())
        error = basis @ weights-truth
        rows.append(dict(placement=name, normalized_corners=weights.tolist(),
                         training_singular_nrad=singular.tolist(),
                         predicted_minus_truth_nrad=error.tolist(),
                         max_abs_nrad=np.max(abs(error), axis=(-2, -1)).tolist()))
    return dict(truth_nrad=truth.tolist(), fits=rows)


def geometry(shift_mm):
    dx, dy = shift_mm
    nominal = np.array([[92., 118., 2., 28.], [86., 112., 3., 29.]])
    boxes = np.stack([nominal, nominal+[dx, dx, dy, dy]], axis=1)
    windows = np.vstack((gates([14., 34.], [12.], 2.), gates([53., 75.], [8.], 2.)))
    return boxes, windows


def audit(n=2, steps=128, shift_mm=(.3, -.4), corners=(.1, .3, .4, .2)):
    if type(n) is not int or n < 1:
        raise ValueError("use a positive integer mesh level")
    gains = normalized_corners(corners)
    boxes, windows = geometry(shift_mm)
    rate = 8192.
    m, k, solid, load, pairs = operators(n, boxes.reshape(-1, 4))
    ref = (m, k, solid) if n == 2 else operators(2, boxes[0, :1])[:3]
    model, _ = setup(32, 128)
    alpha, _ = match(ref[0], ref[1], ref[2]*model["stiffness_s"])
    readings = integrate(m, k, alpha*m, load, pairs, windows*rate, steps, rate)
    return dict(cells=[4*n, n, n], steps=steps, rate_Hz=rate, alpha_per_s=alpha,
                boxes_mm=boxes.tolist(), gates_s=windows.reshape(2, 2, 2, 2).tolist(),
                drives=["translation", "twist"], truth_corners=gains.tolist(),
                **compare(readings.reshape(2, 2, 4, 2, 2, 2), gains))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=2)
    parser.add_argument("--steps", type=int, default=128)
    parser.add_argument("--shift-mm", nargs=2, type=float, default=(.3, -.4))
    parser.add_argument("--corners", nargs=4, type=float, default=(.1, .3, .4, .2))
    print(json.dumps(audit(**vars(parser.parse_args())), allow_nan=False))
