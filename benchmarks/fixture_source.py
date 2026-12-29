"""Cross thermal refinements at fixed continuous heater and mechanical mesh."""
import argparse
import json

import numpy as np

from .fixture_cross import PATH
from .fixture_local import path_cuts
from .fixture_seeds import pair


def stations():
    """Recreate the 56 bench locations from fixture_cross without solving."""
    cuts = np.unique(np.concatenate([path_cuts(PATH, "P1", (10*p, 2*p, n))
                                     for p in (1, 2) for n in (2, 4)]))
    x, w = np.polynomial.legendre.leggauss(7)
    t = (cuts[:-1, None]+np.diff(cuts)[:, None]*(x+1)/2).ravel()
    a, b = np.asarray(PATH).reshape(2, 3)
    return a+t[:, None]*(b-a), np.outer(np.diff(cuts), w/2).ravel()


def study(plane=2, layers=4, mechanical_plane=1, mechanical_layers=2,
          heater_W=1e-5, max_steps=16):
    if not 0 <= heater_W < np.inf:
        raise ValueError("expected nonnegative finite heater power")
    points, weights = stations()
    for p, n in ((plane, layers), (2*plane, layers),
                 (plane, 2*layers), (2*plane, 2*layers)):
        for reflected in (False, True):
            row = pair(mechanical_plane, mechanical_layers, reflected,
                       thermal_plane=p, thermal_layers=n, max_steps=max_steps,
                       heater_W=heater_W, probes=points)
            row.update(requested_W=heater_W, points_m=points.tolist(),
                       normalized_weights=weights.tolist())
            yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("plane", "layers", "mechanical-plane", "mechanical-layers", "max-steps"):
        parser.add_argument("--"+name, type=int, default=argparse.SUPPRESS)
    parser.add_argument("--heater-W", type=float, default=argparse.SUPPRESS)
    for trial in study(**vars(parser.parse_args())):
        print(json.dumps(trial, allow_nan=False), flush=True)
