"""Contrast spatial exposure changes across two fixed Rayleigh damping settings."""
import argparse
from fractions import Fraction as F
import json

from .fixture_gate import slide
from .fixture_gate_signs import _patterns
from .fixture_gate_width import bounds
from .fixture_gate_zeros import locate


def _subtract(left, right):
    """Keep exact binary differences of matching piecewise trajectories."""
    rows = []
    for a, b in zip(left, right, strict=True):
        if a["time_s"] != b["time_s"]:
            raise ValueError("component comparison requires matching trajectory knots")
        rows.append(dict(time_s=a["time_s"], tilt_nrad=F(a["tilt_nrad"])-F(b["tilt_nrad"]),
                         tilt_rate_nrad_s=F(a["tilt_rate_nrad_s"])-F(b["tilt_rate_nrad_s"])))
    return rows


def compare(original, changed, first_s, last_s, width_s, short_s, long_s, *, components=None, sign_margin_nrad=None, budget=128):
    """Keep one trigger and width in all terms of a damping-by-space contrast."""
    inputs = (original, changed)
    if components is not None:
        mass, stiffness = components
        inputs += (mass, stiffness)
    losses = [{k: run.get(k, 0.) for k in ("alpha_per_s", "beta_s")} for run in inputs]
    result = dict(losses=losses)
    if any("unresolved" in run for run in inputs):
        return dict(result, unresolved=[r.get("unresolved") for r in inputs])
    if not all(0 <= value < float("inf") for loss in losses for value in loss.values()):
        raise ValueError("invalid damping parameters")
    if components is not None:
        base, both, alpha, beta = losses
        if (alpha != dict(base, alpha_per_s=both["alpha_per_s"])
                or beta != dict(base, beta_s=both["beta_s"])):
            raise ValueError("single-coefficient runs must complete the Rayleigh rectangle")

    def gates(traces):
        return dict(fixed=slide(traces, first_s, last_s, width_s),
                    zeros=locate(traces, first_s, last_s, width_s),
                    variable=bounds(traces, first_s, last_s, short_s, long_s))

    for key in ("axis", "counts", "mass", "depth", "transfer_J", "substeps", "stations_m"):
        if any(original[key] != run[key] for run in inputs[1:]):
            raise ValueError(f"mismatched {key}")
        result[key] = original[key]
    for name, coarse, fine in (("coarse_time", "base", "space"), ("fine_time", "time", "both")):
        for key in (coarse, fine):
            x = original["rows"][key]
            if any(x[k] != run["rows"][key][k] for run in inputs[1:]
                   for k in ("duration_s", "pulse_steps", "first_pulse_J")):
                raise ValueError("different pulse histories")
        # Reuse the exact four-term integral with damping as the second axis.
        a, b = original["angle_traces"], changed["angle_traces"]
        result[name] = gates(dict(both=b[fine], time=b[coarse], space=a[fine], base=a[coarse]))
        if components is not None:
            m, k = mass["angle_traces"], stiffness["angle_traces"]
            for label, run in (("alpha_change", m), ("beta_change", k)):
                result[name][label] = gates(dict(both=run[fine], time=run[coarse],
                                                 space=a[fine], base=a[coarse]))
            # (both - alpha) - (beta - original), then fine minus coarse.
            result[name]["interaction"] = gates(dict(
                both=_subtract(b[fine], m[fine]), time=_subtract(b[coarse], m[coarse]),
                space=_subtract(k[fine], a[fine]), base=_subtract(k[coarse], a[coarse])))
    if sign_margin_nrad is not None:
        pairs = [(r["angle_traces"][x], r["angle_traces"][y]) for r in (original, changed)
                 for x, y in (("base", "space"), ("time", "both"))]
        result["signs"] = dict(_patterns(pairs, first_s, last_s, short_s, long_s,
                                         budget, sign_margin_nrad), margin_nrad=sign_margin_nrad)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs=2, help="original and changed fixture_pulse_exposure JSON")
    parser.add_argument("--sign-margin-nrad", type=float,
                        help="check common gate sign patterns beyond this nonnegative magnitude")
    parser.add_argument("--budget", type=int, default=128, help="splits per sign pattern")
    parser.add_argument("--components", nargs=2, metavar=("ALPHA", "BETA"),
                        help="paired JSON runs changing only alpha or only beta")
    for key in ("first_s", "last_s", "width_s", "short_s", "long_s"):
        parser.add_argument(key, type=float)
    args = vars(parser.parse_args())
    runs = []
    for path in args.pop("files")+(args.pop("components") or []):
        with open(path, encoding="utf8") as source:
            runs.append(json.load(source))
    print(json.dumps(compare(*runs[:2], components=runs[2:] or None, **args), allow_nan=False))
