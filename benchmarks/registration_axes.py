"""Separate directional Q2 refinement and finite-pulse integration errors."""
import argparse
from itertools import combinations
import json

import numpy as np

from .patch_registration import hex_responses, setup
from .pulse_audit import RATE
from .registration_design import readings
from .registration_holdout import TEST_MS


def contrasts(values):
    """Increment at the coarse corner and mixed finite differences."""
    effects = {}
    for size in (1, 2, 3):
        for axes in combinations("xyz", size):
            change = sum((-1)**(size-k)*values["".join(part)]
                         for k in range(size+1) for part in combinations(axes, k))
            effects["".join(axes)] = change.tolist()
    return effects


def newmark(mat, windows, shifts_ms, steps):
    """Average acceleration on structural coordinates, exact base displacement."""
    if steps < 1:
        raise ValueError("use positive steps per pulse")
    n = (len(mat)-6)//2
    k = -mat[n:2*n, :n]
    c = -mat[n:2*n, n:2*n]
    load = mat[n:2*n, -6:-4]
    taps = mat[-2:, :n]
    gates = windows+np.array(shifts_ms)[:, None, None]*.001*RATE
    if np.min(gates) < 0 or np.any(gates[:, :, 1] <= gates[:, :, 0]):
        raise ValueError("positive exposures must start at or after zero")
    knots = np.union1d(gates, [0., .125, 1., 1.125])
    q, v, acc = np.zeros((3, n, 2))
    area = np.zeros((len(knots), 2, 2))
    for i, (a, b) in enumerate(zip(knots, knots[1:])):
        count = int(np.ceil((b-a)*steps))
        h = (b-a)/count
        inv = np.linalg.solve(np.eye(n)+.5*h*c+.25*h*h*k, np.eye(n))
        # Integrate each gated sine twice from rest, retaining its final offset.
        phase = np.clip(np.linspace(a, b, count+1)[1:, None]-[0., .125], 0., 1.)
        base = (phase-np.sin(2*np.pi*phase)/(2*np.pi))*[1., .5]/(2*np.pi)
        integral = .5*q
        for displacement in base:
            p = q+h*v+.25*h*h*acc
            w = v+.5*h*acc
            acc = inv @ (load*displacement-k @ p-c @ w)
            q = p+.25*h*h*acc
            v = w+.5*h*acc
            integral += q
        area[i+1] = area[i]+h*(taps @ (integral-.5*q))
    idx = np.searchsorted(knots, gates)
    means = ((area[idx[:, :, 1], [0, 1]]-area[idx[:, :, 0], [0, 1]])
             /np.diff(gates, axis=2))
    return (means[:, 0]-means[:, 1]).ravel()*1.e9/(.075*RATE**2)


def audit(n=4, modes=24):
    if n < 1 or modes < 1:
        raise ValueError("use positive grid and mode counts")
    model, _ = setup(32, 128)
    exposure = model["exposure"]
    windows = np.array(exposure["windows_s"]).reshape(2, 2)*RATE
    windows[1] += exposure["far_offset_s"]*RATE
    values, rows = {}, {}
    for size in range(4):
        for axes in combinations("xyz", size):
            x, y, z = (n+int(a in axes) for a in "xyz")
            mat, = hex_responses(model, [[26.3, 25.6, -5.8, 1.45]], .9, modes, x, yz=(y, z))
            key = "".join(axes)
            values[key] = readings(mat, windows, TEST_MS)
            row = dict(cells=[4*x, y, z], reference_nrad=values[key].tolist())
            if size in (0, 3):
                row["newmark_minus_exponential_nrad"] = {
                    str(steps): (newmark(mat, windows, TEST_MS, steps)-values[key]).tolist()
                    for steps in (512, 2048, 8192)}
            rows[key or "base"] = row
    return dict(modes=modes, shifts_ms=TEST_MS, pulse_order=["translation", "twist"],
                grids=rows, effects_nrad=contrasts(values),
                total_nrad=(values["xyz"]-values[""]).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=4)
    parser.add_argument("--modes", type=int, default=24)
    print(json.dumps(audit(**vars(parser.parse_args())), allow_nan=False))
