"""Compare layer zero shifts from contact-front depth, feedback and thermal replay."""
import argparse
from fractions import Fraction as F
import json
from math import isfinite

from os_physics.panel_partition import _range
from .fixture_gate_zeros import locate
from .fixture_layer_split import _sweeps
from .fixture_pressure_time import _pairs


def band(pair, first, last, width, margin, tolerance):
    """Enclose every possible zero under a uniform contrast perturbation."""
    if not isfinite(margin) or margin < 0:
        raise ValueError("require nonnegative finite margin")
    base, space = pair
    roots = {}
    for key, sign in (("lower", -1), ("central", 0), ("upper", 1)):
        shifted = [dict(r, tilt_nrad=F(r["tilt_nrad"])+sign*F(margin)) for r in space]
        result = locate(dict(base=base, space=shifted), first, last, width,
                        contrast="space_at_coarse_time", tolerance_s=tolerance)
        roots[key] = result
    if any(len(r["zeros"]) != 1 or r["zeros"][0]["kind"] != "crossing"
           or r["endpoint_signs"] != [1, -1] for r in roots.values()):
        return dict(roots=roots, unresolved="require one descending crossing for each shifted curve")
    limits = {k: r["zeros"][0]["trigger_s"] for k, r in roots.items()}
    return dict(central_s=limits["central"], possible_s=[limits["lower"][0], limits["upper"][1]])


def compare(coarse, fine, fronts, first=0., last=1e-6, width=1e-6, margin=1e-10, tolerance=1e-15):
    if len(fronts) != 3 or [r["depth"] for r in fronts] != [fine["depth"]+i for i in (-1, 0, 1)]:
        raise ValueError("need adjacent depths around the pressure replay")
    if any("unresolved" in r for r in (coarse, fine, *fronts)):
        return dict(unresolved="incomplete histories")
    _, original, replay, live = _pairs(coarse, fine)
    meta, levels = _sweeps(fronts, 0., front=True)
    if (any(r["counts"] != fronts[0]["counts"] for r in fronts)
            or meta["counts"][1] != 1 or meta["substeps"] != coarse["substeps"]
            or any(meta[k] != coarse[k] for k in ("alpha_per_s", "beta_s"))
            or levels[0][1][2:4] != original or levels[1][1][2:4] != live):
        raise ValueError("front sweeps must match both live replay traces and settings")
    fixed = [row["traces"]["fixed"] for row in fine["rows"]]
    if any([p["time_s"] for p in a] != [p["time_s"] for p in b] for a, b in zip(live, fixed)):
        raise ValueError("different fixed return clock")
    pairs = dict(replay=replay, fixed=fixed, live=live, shallower=levels[1][1][:2], deeper=levels[1][1][4:])
    data = {k: band(pair, first, last, width, margin, tolerance) for k, pair in pairs.items()}
    out = dict(depth=fine["depth"], margin_nrad=margin, trigger_s=[first, last], width_s=width, paths=data)
    if any("unresolved" in r for r in data.values()):
        return dict(out, unresolved="zero locations undecided")

    def difference(row, key):
        a, b = map(F, row[key])
        c, d = map(F, data["live"][key])
        return _range([a-d, b-c])
    shifts = {k: {key: difference(row, key) for key in ("central_s", "possible_s")}
              for k, row in data.items() if k != "live"}
    return dict(out, minus_live=shifts)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files", nargs=5)
    p.add_argument("--margin", type=float, default=1e-10)
    p.add_argument("--tolerance", type=float, default=1e-15)
    args = vars(p.parse_args())
    cases = []
    for filename in args.pop("files"):
        with open(filename) as stream:
            cases.append(json.load(stream))
    print(json.dumps(compare(*cases[:2], cases[2:], **args), allow_nan=False))
