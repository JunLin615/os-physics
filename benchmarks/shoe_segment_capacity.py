"""Audit allocation work against unrounded linear-cap integrals."""
import argparse
from fractions import Fraction
import json
import math

from .shoe_partner_common_heat import compare


def exceeds(work, chord, *, active):
    """Compare positive work to integral(cap) times maximum flow / stiffness."""
    a, b = map(Fraction, chord["cap_Pa"])
    lo, hi = map(Fraction, chord["interval"])
    if active:
        lo = max(lo, Fraction(chord["onset"]))
    if hi <= lo:
        return work > 0
    area = (hi-lo)*(a+(b-a)*(lo+hi)/2)
    demand = Fraction(work)*Fraction(chord["stiffness_Pa_m"])+area*(b-a)
    return demand > 0 and demand*demand > area*area*sum(
        Fraction(x)**2 for x in chord["change_Pa"])


def summarize(pieces):
    cells = {}
    for index, plate, piece in pieces:
        chord = piece["chord"]
        work = piece["work_J_m2"]
        moment = piece["mean"]
        flag = "missing" if moment is None else "over" if moment["over_capacity"] else "within"
        active = exceeds(work, chord, active=True)
        full = exceeds(work, chord, active=False)
        a, b = chord["cap_Pa"]
        kind = "opening" if not b else "closing" if not a else "positive"
        key = (kind, flag, active, full)
        row = cells.setdefault(key, dict(caps=kind, original=flag, active_over=active,
                                         full_over=full, count=0, work_J=0., original_excess_J=0.))
        row["count"] += 1
        heat = plate+piece["shoe_J"]
        row["work_J"] += heat
        excess = heat*moment["excess_fraction"] if moment else 0.
        row["original_excess_J"] += excess
        if "example" not in row or excess > row["example"]["excess_J"]:
            row["example"] = dict(index=index, work_J_m2=work, chord=chord, excess_J=excess)
    return dict(pieces=len(pieces), groups=list(cells.values()),
                total_J=math.fsum(r["work_J"] for r in cells.values()))


def study(rows, bins=8, allocation=2, strip_order=6):
    capture = {}
    compare({"path": rows}, bins=bins, allocation=allocation, strip_order=strip_order,
            cuts_m=(1e-5, 2e-5, 3e-5), plate_capture=capture, work_moments=True, chord_inputs=True)
    return summarize(capture["path"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path")
    parser.add_argument("--bins", type=int, default=8)
    parser.add_argument("--allocation", type=int, default=2)
    parser.add_argument("--strip-order", type=int, default=6)
    args = vars(parser.parse_args())
    with open(args.pop("path")) as file:
        print(json.dumps(study(json.load(file), **args), allow_nan=False))
