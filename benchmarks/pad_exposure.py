"""Synthetic heated pad comparison at a common exposure and cooldown time."""
import argparse
import json
import math

import numpy as np
from os_physics import solve
if __package__:
    from .mounted import build
else:
    from mounted import build


def pulse(pad, n, count, watts=.5):
    if count < 4 or count % 4:
        raise ValueError("use a multiple of four intervals per leg")
    model = build(n, pad, watts)
    cold, hot, _ = model["steps"]
    model["metadata"].pop("increments")
    model["metadata"]["intervals_per_leg"] = count
    model.update(steps=[cold]+[hot]*count+[cold]*count, relaxation=1.)
    # One second of preload precedes the optical clock.
    model["thermal"].update(times_s=[0.]+[1.+40*i/count for i in range(2*count+1)],
                            initial_K=[300.]*len(model["structure"]["nodes_m"]),
                            capacity_J_m3K=[2.e6])
    return model


def exposure(samples):
    """Uniform-time trapezoidal average including both shutter endpoints."""
    values = np.asarray(samples)
    return float((values[1:]+values[:-1]).mean()/2)


def compare(model):
    history = solve(model)["history"]
    x = np.array(model["structure"]["nodes_m"])
    ids = np.flatnonzero((x[:,2] == .005) &
                         (np.abs(x[:,:2] - .01*np.rint(x[:,:2]/.01)).max(axis=1) < 1e-12))
    if len(ids) != 15:
        raise ValueError("check common gauge coverage")
    def points(step):
        return np.asarray(step["structure"]["deformed_m"])[ids]
    baseline = points(history[0])
    angles = []
    for step in history:
        pose = solve(dict(kind="transfer", operation="pose", source="synthetic pulse",
                          frame="bench", points_m=baseline.tolist(),
                          displacement_m=(points(step)-baseline).tolist()))
        r = pose["rotation"]
        angles.append(math.atan2(r[0][2], r[2][2]))
    n = model["metadata"]["intervals_per_leg"]
    window = np.array(angles[3*n//4:n+1])
    mean = exposure(window)
    # Decimation changes only quadrature, preserving every solver step.
    decimated = exposure(window[::2]) if n % 8 == 0 else None
    return dict(**model["metadata"], exposure_rad=mean, alternate_samples_rad=decimated,
                end_rad=angles[n],
                cooldown_rad=angles[-1], hot_peak_K=max(history[n]["temperature_K"]),
                cooldown_peak_K=max(history[-1]["temperature_K"]),
                input_J=sum(h["input_J"] for h in history),
                worst_balance_J=max(abs(h["imbalance_J"]) for h in history),
                thermal_solves=sum(len(h["iterations"]) for h in history),
                newton_lu=sum(sum(h["iterations"]) for h in history))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", choices=["inner","outer"])
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(pulse(args.emit, 2, 8)))
    else:
        for n, count in ((1,8),(1,16),(2,8),(2,16),(2,32),(3,16),(4,16)):
            for pad in ("inner","outer"):
                print(json.dumps(compare(pulse(pad,n,count)), allow_nan=False), flush=True)
