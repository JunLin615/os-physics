"""Compare pressure-induced thermal loads on the same six support test functions."""
import argparse
import json

import numpy as np

from benchmarks.fixture_layer_split import _sweeps
from benchmarks.fixture_transfer import basis, SIZE


def restrict(load, p, layers):
    """Transpose of interpolation from coarse hats on the 2 x 8 mm support."""
    field = np.asarray(load, float)
    shape = (layers+1, 2*p+1, 10*p+1)
    if field.shape != (np.prod(shape),) or not np.isfinite(field).all():
        raise ValueError("expected a finite registered thermal load vector")
    z, y, x = np.nonzero(field.reshape(shape))
    if np.any(z != 0) or np.any(x < 9*p):
        raise ValueError("return outside support")
    points = np.column_stack((x/(10*p), y/(2*p), z))*SIZE
    h = basis(points, (10, 2, 1), "P1")
    return (h.T @ field.reshape(shape)[z, y, x])[[9, 10, 20, 21, 31, 32]]


def study(run):
    out, levels = _sweeps([run], 0.)
    p, t, _, _ = run["counts"]
    for (steps, _), keys in zip(levels, (("base", "space"), ("time", "both"))):
        fields, forces = [], []
        for key, layers in zip(keys, (t, 2*t)):
            history = run["rows"][key]["history"]
            if [r["step"] for r in history] != list(range(1, steps+1)):
                raise ValueError("incomplete or out-of-order return history")
            fields.append(np.array([restrict(r["pressure_return_J"], p, layers) for r in history]))
            forces.append(np.array([r["reaction_change_N"] for r in history]))
        contrast = fields[1]-fields[0]
        signed = contrast.sum(axis=0)
        out["levels"].append(dict(total_steps=steps, original_J=fields[0].tolist(),
                                  doubled_J=fields[1].tolist(), difference_J=contrast.tolist(),
                                  cumulative_J=signed.tolist(), net_J=float(signed.sum()),
                                  absolute_sum_J=float(np.abs(contrast).sum()),
                                  reaction_difference_N=(forces[1]-forces[0]).tolist()))
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=argparse.FileType())
    print(json.dumps(study(json.load(parser.parse_args().file)), allow_nan=False))
