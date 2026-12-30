"""Separate front bisection from subsequent joint layer refinement at fixed front depth."""
import argparse
import json
from fractions import Fraction
from math import isfinite

from .fixture_gate_width import bounds
from .fixture_patch_pulse import redistribute


def split(front, joint, first_s, last_s, short_s, long_s, *, threshold_nrad, error_nrad=0.):
    """Enclose three signed effects on the same trigger and duration box."""
    if front["axis"] != "front_depth" or joint["axis"] != "coupled_layers":
        raise ValueError("expected front_depth followed by coupled_layers")
    if not all(isfinite(v) and v >= 0 for v in (threshold_nrad, error_nrad)):
        raise ValueError("need finite nonnegative threshold and contrast error")
    fields = ("counts", "mass", "depth", "transfer_J", "substeps", "stations_m")
    if any(front[k] != joint[k] for k in fields):
        raise ValueError("different starting mesh, mass, stations or pulse settings")
    output = {k: front[k] for k in fields}
    for key in ("alpha_per_s", "beta_s"):
        value = front.get(key, 0.)
        if value != joint.get(key, 0.) or not 0 <= value < float("inf"):
            raise ValueError("different or invalid damping")
        output[key] = value
    output.update(threshold_nrad=threshold_nrad, error_nrad=error_nrad,
                  trigger_s=[first_s, last_s], width_s=[short_s, long_s])
    if any("unresolved" in run for run in (front, joint)):
        return dict(output, unresolved=[run.get("unresolved") for run in (front, joint)])

    def effect(a, b):
        box = bounds(dict(base=a, space=b), first_s, last_s, short_s, long_s,
                     contrast="space_at_coarse_time")
        box.pop("contrast")
        low, high = box["minimum_nrad"][0], box["maximum_nrad"][1]
        sign = 1 if low > error_nrad else -1 if high < -error_nrad else None
        limit = Fraction(threshold_nrad) - Fraction(error_nrad)
        status = "below" if max(abs(low), abs(high)) < limit else "unresolved"
        upper = Fraction(threshold_nrad) + Fraction(error_nrad)
        if low > upper or high < -upper:
            status = "above"
        return dict(envelope=box, sign=sign, absolute_contrast=status)

    plane, layers = front["counts"][:2]
    levels = []
    for i, (left, right) in enumerate((("base", "space"), ("time", "both"))):
        steps = front["substeps"] << i
        clocks = []
        for run in (front, joint):
            for key in (left, right):
                row = run["rows"][key]
                trace = run["angle_traces"][key]
                if row["pulse_steps"] != steps or len(trace) != 2*steps+1:
                    raise ValueError("wrong step count")
                count = layers*2 if run is joint and key == right else layers
                expected = redistribute((10*plane, 2*plane, count), front["transfer_J"])
                if row["first_pulse_J"] != expected.tolist():
                    raise ValueError("unregistered pulse")
                clocks.append((row["duration_s"], [x["time_s"] for x in trace]))
        if any(clock != clocks[0] for clock in clocks):
            raise ValueError("different actual times")
        a, b = (front["angle_traces"][k] for k in (left, right))
        c = joint["angle_traces"][right]
        if a != joint["angle_traces"][left]:
            raise ValueError("baseline trajectories differ")
        levels.append(dict(total_steps=2*steps, front=effect(a, b),
                           layers_after_front=effect(b, c), combined=effect(a, c)))
    return dict(output, levels=levels)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files", nargs=2)
    for name in ("first_s", "last_s", "short_s", "long_s", "threshold_nrad"):
        p.add_argument(name, type=float)
    p.add_argument("--error-nrad", type=float, default=0.)
    args = vars(p.parse_args())
    runs = []
    for path in args.pop("files"):
        with open(path, encoding="utf8") as stream:
            runs.append(json.load(stream))
    print(json.dumps(split(*runs, **args), allow_nan=False))
