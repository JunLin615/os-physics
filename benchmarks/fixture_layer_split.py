"""Separate thermal and mechanical thickness effects at fixed contact-front depth."""
import argparse
import json
from math import isfinite

from .fixture_gate_width import bounds
from .fixture_patch_pulse import redistribute


def _sweeps(runs, error_nrad, *, front=False):
    coarse = runs[0]
    if not isfinite(error_nrad) or error_nrad < 0:
        raise ValueError("finite nonnegative contrast error required")
    fields = ("transfer_J", "mass", "substeps", "stations_m")
    if not front:
        fields += ("depth",)
    if any(run["axis"] != "thermal_layers" for run in runs):
        raise ValueError("expected thermal_layers sweeps")
    if any(coarse[k] != run[k] for run in runs for k in fields):
        raise ValueError("inconsistent front, pulse or monitoring settings")
    out = {k: coarse[k] for k in fields}
    out.update(counts=coarse["counts"], error_nrad=error_nrad, levels=[])
    if front:
        out.update(front_depths=[run["depth"] for run in runs])
    for field in ("alpha_per_s", "beta_s"):
        value = coarse.get(field, 0.)
        if not 0 <= value < float("inf") or any(value != run.get(field, 0.) for run in runs):
            raise ValueError("different or invalid damping")
        out[field] = value
    if any("unresolved" in run for run in runs):
        return dict(out, unresolved=[run.get("unresolved") for run in runs]), []

    levels = []
    duration = coarse["rows"]["base"]["duration_s"]
    for index, keys in enumerate((("base", "space"), ("time", "both"))):
        steps = coarse["substeps"] << index
        traces = []
        times = [i*(duration/(2*steps)) for i in range(2*steps+1)]
        for run in runs:
            p, t, _, _ = run["counts"]
            for layers, key in zip((t, 2*t), keys):
                row = run["rows"][key]
                trace = run["angle_traces"][key]
                if (row["pulse_steps"] != steps or row["duration_s"] != duration
                        or [r["time_s"] for r in trace] != times):
                    raise ValueError("different actual clocks")
                pulse = redistribute((10*p, 2*p, layers), coarse["transfer_J"])
                if row["first_pulse_J"] != pulse.tolist():
                    raise ValueError("unregistered heat pulse")
                traces.append(trace)
        levels.append((2*steps, traces))
    return dict(out, duration_s=duration), levels


def _effect(traces, contrast, gate, error_nrad):
    box = bounds(traces, *gate, contrast=contrast)
    box.pop("contrast", None)
    low, high = box["minimum_nrad"][0], box["maximum_nrad"][1]
    sign = 1 if low > error_nrad else -1 if high < -error_nrad else None
    return dict(envelope=box, sign=sign)


def split(coarse, fine, first_s, last_s, short_s, long_s, *, error_nrad=0., front=False):
    """Read thermal-layer sweeps crossed with either mechanical thickness or contact depth."""
    p, t, q, m = coarse["counts"]
    if front:
        if (list(fine["counts"]) != [p, t, q, m]
                or any(type(run["depth"]) is not int or run["depth"] < 0 for run in (coarse, fine))
                or fine["depth"] != coarse["depth"]+1):
            raise ValueError("increase only front depth by one")
    elif list(fine["counts"]) != [p, t, q, 2*m]:
        raise ValueError("double only the mechanical layer count")
    out, levels = _sweeps((coarse, fine), error_nrad, front=front)
    gate = (first_s, last_s, short_s, long_s)

    def difference(a, b):
        return _effect(dict(base=a, space=b), "space_at_coarse_time", gate, error_nrad)

    for steps, traces in levels:
        a, b, c, d = traces
        # Use the time slot for the second spatial axis.
        mixed = _effect(dict(base=a, space=b, time=c, both=d), "interaction", gate, error_nrad)
        axis = "front" if front else "mechanical"
        level = dict(total_steps=steps, thermal=difference(a, b), interaction=mixed,
                     joint=difference(a, d))
        level[axis] = difference(a, c)
        level["thermal_after_"+axis] = difference(c, d)
        level[axis+"_after_thermal"] = difference(b, d)
        out["levels"].append(level)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs=2)
    for name in ("first_s", "last_s", "short_s", "long_s"):
        parser.add_argument(name, type=float)
    parser.add_argument("--front", action="store_true")
    parser.add_argument("--error-nrad", type=float, default=0.)
    args = vars(parser.parse_args())
    runs = []
    for path in args.pop("files"):
        with open(path, encoding="utf8") as stream:
            runs.append(json.load(stream))
    print(json.dumps(split(*runs, **args), allow_nan=False))
