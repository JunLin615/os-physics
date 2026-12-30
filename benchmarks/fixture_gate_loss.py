"""Contrast spatial exposure changes across two fixed Rayleigh damping settings."""
import argparse
import json

from .fixture_gate import slide
from .fixture_gate_width import bounds
from .fixture_gate_zeros import locate


def compare(original, changed, first_s, last_s, width_s, short_s, long_s):
    """Keep one trigger and width in all terms of a damping-by-space contrast."""
    inputs = (original, changed)
    losses = [{k: run.get(k, 0.) for k in ("alpha_per_s", "beta_s")} for run in inputs]
    result = dict(losses=losses)
    if any("unresolved" in run for run in inputs):
        return dict(result, unresolved=[r.get("unresolved") for r in inputs])
    if not all(0 <= value < float("inf") for loss in losses for value in loss.values()):
        raise ValueError("invalid damping parameters")
    for key in ("axis", "counts", "mass", "depth", "transfer_J", "substeps", "stations_m"):
        if original[key] != changed[key]:
            raise ValueError(f"mismatched {key}")
        result[key] = original[key]
    for name, coarse, fine in (("coarse_time", "base", "space"), ("fine_time", "time", "both")):
        for key in (coarse, fine):
            x, y = [run["rows"][key] for run in inputs]
            if any(x[k] != y[k] for k in ("duration_s", "pulse_steps", "first_pulse_J")):
                raise ValueError("different pulse histories")
        # Reuse the exact four-term integral with damping as the second axis.
        a, b = [run["angle_traces"] for run in inputs]
        traces = dict(both=b[fine], time=b[coarse], space=a[fine], base=a[coarse])
        result[name] = dict(fixed=slide(traces, first_s, last_s, width_s),
                            zeros=locate(traces, first_s, last_s, width_s),
                            variable=bounds(traces, first_s, last_s, short_s, long_s))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs=2, help="original and changed fixture_pulse_exposure JSON")
    for key in ("first_s", "last_s", "width_s", "short_s", "long_s"):
        parser.add_argument(key, type=float)
    args = vars(parser.parse_args())
    runs = []
    for path in args.pop("files"):
        with open(path, encoding="utf8") as source:
            runs.append(json.load(source))
    print(json.dumps(compare(*runs, **args), allow_nan=False))
