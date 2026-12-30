"""Can the thermal history alone switch a layer decision on matched mechanical steps?"""
import argparse
from fractions import Fraction
import json
from math import isfinite

from os_physics.panel_partition import _range
from .fixture_gate_zeros import locate
from .fixture_layer_split import _effect
from .fixture_pressure_time import _pairs, split


def crossing(coarse, fine, width=1.e-6, first=0., last=1.e-6, jitter=1.e-11,
             margin=1.e-10, tolerance=1.e-15, trigger=None):
    if any("unresolved" in r for r in (coarse, fine)):
        return dict(unresolved="incomplete pressure replay")
    if not 0 < jitter < width or not isfinite(margin) or margin < 0:
        raise ValueError("need positive jitter below width and a finite nonnegative margin")
    steps, original, replay, live = _pairs(coarse, fine)
    pairs = {k: dict(base=a, space=b) for k, (a, b) in
             zip(("original", "replay", "live"), (original, replay, live))}
    contrast = "space_at_coarse_time"
    roots = {k: locate(pair, first, last, width, contrast=contrast, tolerance_s=tolerance)
             for k, pair in pairs.items()}
    out = dict(roots=roots, steps=[steps, 2*steps], margin_nrad=margin)
    bands = []
    for key in ("replay", "live"):
        r = roots[key]["zeros"]
        if len(r) != 1 or r[0]["kind"] != "crossing":
            return dict(out, unresolved="need a single isolated interior crossing per path")
        bands.append(r[0]["trigger_s"])
    (a, b), (c, d) = bands
    out["replay_minus_live_s"] = _range([Fraction(a)-Fraction(d), Fraction(b)-Fraction(c)])
    if trigger is None and max(a, c) <= min(b, d):
        return dict(out, unresolved="crossing brackets overlap")
    start = .5*(max(a, c)+min(b, d)) if trigger is None else trigger
    if not isfinite(start):
        raise ValueError("finite trigger required")
    out.update(center_s=start, center_source="midpoint" if trigger is None else "specified")
    box = [start-jitter, start+jitter, width-jitter, width+jitter]
    if box[0] < first or box[1] > last or box[1]+box[3] > original[0][-1]["time_s"]:
        return dict(out, unresolved="requested jitter exceeds the available domain")
    effects = {k: _effect(pair, contrast, box, margin) for k, pair in pairs.items()}
    out.update(clock_s=box, effects=effects, contributions=split(coarse, fine, box, margin))
    if {effects[k]["sign"] for k in ("replay", "live")} != {-1, 1}:
        out["unresolved"] = "no robust opposite signs at the selected center"
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files", nargs=2)
    p.add_argument("--width", type=float, default=1.e-6)
    p.add_argument("--first", type=float, default=0.)
    p.add_argument("--last", type=float, default=1.e-6)
    p.add_argument("--trigger", type=float, help="use the same center in seconds across runs")
    p.add_argument("--jitter", type=float, default=1.e-11)
    p.add_argument("--margin", type=float, default=1.e-10)
    p.add_argument("--tolerance", type=float, default=1.e-15)
    args = vars(p.parse_args())
    cases = []
    for filename in args.pop("files"):
        with open(filename) as stream:
            cases.append(json.load(stream))
    print(json.dumps(crossing(*cases, **args), allow_nan=False))
