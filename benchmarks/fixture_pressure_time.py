"""Split a thermal-layer exposure change into dynamics and temperature history terms."""
import argparse
import json
from math import isfinite

from .fixture_layer_split import _effect


def stopping(report):
    """Expand legacy settings where all force solves used the same tolerance."""
    force = report.get("tolerance_N", 1.e-11)
    settings = dict(tolerance_N=force, tolerance_K=report.get("tolerance_K", 1.e-9),
                    initial_tolerance_N=report.get("initial_tolerance_N", force),
                    dynamic_tolerance_N=report.get("dynamic_tolerance_N", force))
    if not all(isfinite(v) and v > 0 for v in settings.values()):
        raise ValueError("require positive stopping tolerances")
    return settings


def _pairs(coarse, fine):
    if (2*coarse["substeps"] != fine["substeps"] or
            any(coarse[k] != fine[k] for k in ("alpha_per_s", "beta_s", "depth"))):
        raise ValueError("double only the temperature update count")
    if stopping(coarse) != stopping(fine):
        raise ValueError("require matching positive stopping tolerances")
    steps = 2*coarse["substeps"]

    def pair(report, label, n):
        if [r["thermal_layers"] for r in report["rows"]] != [1, 2]:
            raise ValueError("require both thermal layers")
        values = []
        for row in report["rows"]:
            if label not in row["traces"]:
                raise ValueError("rerun coarse report with --subdivisions 2")
            trace = row["traces"][label]
            if [s["time_s"] for s in trace] != [i*(6.e-6/n) for i in range(n+1)]:
                raise ValueError("unexpected dynamics clock")
            values.append(trace)
        return values

    original = pair(coarse, "full", steps)
    intermediate = pair(coarse, "mechanical_x2", 2*steps)
    final = pair(fine, "full", 2*steps)

    return steps, original, intermediate, final


def split(coarse, fine, clock, margin=0.):
    if not isfinite(margin) or margin < 0:
        raise ValueError("require nonnegative finite margin")
    if any("unresolved" in r for r in (coarse, fine)):
        return dict(unresolved=[r.get("unresolved") for r in (coarse, fine)])
    steps, original, intermediate, final = _pairs(coarse, fine)

    def effect(a, b):
        return _effect(dict(base=a[0], space=a[1], time=b[0], both=b[1]),
                       "interaction", clock, margin)
    return dict(steps=[steps, 2*steps], margin_nrad=margin,
                dynamics=effect(original, intermediate),
                temperature_history=effect(intermediate, final),
                joint=effect(original, final))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files", nargs=2)
    p.add_argument("--clock", type=float, nargs=4, default=[4.9e-7, 5.1e-7, 9.9e-7, 1.01e-6])
    p.add_argument("--margin-nrad", type=float, default=1.e-10)
    args = p.parse_args()
    cases = []
    for filename in args.files:
        with open(filename) as stream:
            cases.append(json.load(stream))
    print(json.dumps(split(*cases, args.clock, args.margin_nrad), allow_nan=False))
