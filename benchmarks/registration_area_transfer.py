"""Fit sensor weights across grids and damping laws, then transfer without refitting."""
import argparse
import json

import numpy as np

from os_physics.area_response import normalized_corners
from .registration_absolute import match
from .registration_full import integrate, setup
from .registration_response import fit, geometry, operators


def score(source, reference, gains):
    """Arrays by layout, placement, time block, gate, drive and corner."""
    observed = reference[:, 1] @ gains
    physical = source[:, 1] @ gains
    rows = []
    for i, name in enumerate(("nominal", "corrected")):
        basis = source[:, i]
        weights, singular = fit(basis[0, 0].reshape(-1, 4), observed[0, 0].ravel())
        prediction = basis @ weights
        # Ordered changes reconstruct the signed error, including cancellations.
        effects = dict(model=physical-observed,
                       placement=basis @ gains-physical,
                       calibration=prediction-basis @ gains,
                       total=prediction-observed,
                       transfer=reference[:, i] @ weights-observed,
                       weights_only=reference[:, 1] @ (weights-gains))
        rows.append(dict(placement=name, normalized_corners=weights.tolist(),
                         training_singular_nrad=singular.tolist(),
                         signed_nrad={k: v.tolist() for k, v in effects.items()},
                         max_abs_nrad={k: np.max(abs(v), axis=(-2, -1)).tolist()
                                       for k, v in effects.items()}))
    return rows


def audit(levels=(2, 3), steps=128, shift_mm=(.3, -.4), corners=(.1, .3, .4, .2)):
    if (len(levels) != 2 or any(type(n) is not int or n < 1 for n in levels)
            or levels[0] >= levels[1]):
        raise ValueError("use two increasing positive mesh levels")
    if type(steps) is not int or steps < 8 or steps % 8:
        raise ValueError("use positive multiples of eight steps per period")
    gains = normalized_corners(corners)
    boxes, windows = geometry(shift_mm)
    rate = 8192.
    model, _ = setup(32, 128)
    beta = model["stiffness_s"]
    base = operators(2, boxes.reshape(-1, 4))
    alpha, _ = match(base[0], base[1], base[2]*beta)
    records = {}
    for n in levels:
        m, k, solid, load, pairs = base if n == 2 else operators(n, boxes.reshape(-1, 4))
        for law, damping in (("mass", alpha*m), ("solid", beta*solid)):
            y = integrate(m, k, damping, load, pairs, windows*rate, steps, rate)
            records[n, law] = np.moveaxis(y.reshape(2, 2, 4, 2, 2, 2), 2, -1)
    reference = records[levels[1], "mass"]
    rows = [dict(cells=[4*n, n, n], damping=law, fits=score(source, reference, gains))
            for (n, law), source in records.items()]
    return dict(steps=steps, rate_Hz=rate, alpha_per_s=alpha, beta_s=beta,
                boxes_mm=boxes.tolist(), gates_s=windows.reshape(2, 2, 2, 2).tolist(),
                drives=["translation", "twist"], truth_corners=gains.tolist(),
                reference_cells=[4*levels[1], levels[1], levels[1]], reference_damping="mass",
                reference_nrad=(reference[:, 1] @ gains).tolist(), rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--levels", nargs=2, type=int, default=(2, 3))
    parser.add_argument("--steps", type=int, default=128)
    parser.add_argument("--shift-mm", nargs=2, type=float, default=(.3, -.4))
    parser.add_argument("--corners", nargs=4, type=float, default=(.1, .3, .4, .2))
    print(json.dumps(audit(**vars(parser.parse_args())), allow_nan=False))
