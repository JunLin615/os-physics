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


def _midpoint(y, direction):
    return (Fraction(y)+Fraction(math.nextafter(y, direction)))/2


def rounding(work, chord):
    """Necessary full-span tests allowing one rounding at each reported value."""
    first, last = chord["cumulative_J_m2"]
    low = max(Fraction(0), _midpoint(last, 0.)-_midpoint(first, math.inf))
    return (exceeds(_midpoint(work, 0.), chord, active=False),
            low > 0 and exceeds(low, chord, active=False))


def excess_box(work, heat, chord):
    """Enclose the full-span positive excess, in units of 2^-180 J."""
    a, b = map(Fraction, chord["cap_Pa"])
    lo, hi = map(Fraction, chord["interval"])
    area = (hi-lo)*(a+(b-a)*(lo+hi)/2)
    squared = sum(Fraction(x)**2 for x in chord["change_Pa"])
    # Fixed-point lower and upper bounds on the irrational stress norm.
    units = 1 << 160
    root = math.isqrt(int(squared*units**2))

    def scaled(x):
        flow = max(0, Fraction(x, units)-(b-a))
        cap = area*flow/Fraction(chord["stiffness_Pa_m"])
        return max(0, 1-cap/Fraction(work))*heat*(1 << 180)

    return math.floor(scaled(root+1)), math.ceil(scaled(root))


def summarize(pieces, *, details=False):
    records = []
    cells = {}
    total_low = total_high = 0
    after_work = after_cumulative = 0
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
        once = twice = False
        if full:
            once, twice = rounding(work, chord)
            after_work += int(once)
            after_cumulative += int(twice)
            lower, upper = excess_box(work, Fraction(plate)+Fraction(piece["shoe_J"]), chord)
            total_low += lower
            total_high += upper
        if details:
            records.append(dict(piece=len(records),source_bin=index,allocation_bin=piece["bin"],
                                fraction=piece["fraction"],shoe_yz_m=piece["shoe_yz_m"],
                                nodes=piece["nodes"],shoe_J=piece["shoe_J"],platen_J=plate,
                                work_J_m2=work,chord=chord,original=flag,
                                active_over=active,full_over=full,
                                over_after_work_rounding=once,over_after_cumulative_rounding=twice))
        row["work_J"] += heat
        excess = heat*moment["excess_fraction"] if moment else 0.
        row["original_excess_J"] += excess
        if "example" not in row or excess > row["example"]["excess_J"]:
            row["example"] = dict(index=index, work_J_m2=work, chord=chord, excess_J=excess)
    from os_physics.monitor_bracket import _round
    extra = dict(records=records) if details else {}
    return dict(**extra,pieces=len(pieces), groups=list(cells.values()),
                over_after_work_rounding=after_work, over_after_cumulative_rounding=after_cumulative,
                excess_full_J=[_round(Fraction(total_low, 1 << 180), -1),
                               _round(Fraction(total_high, 1 << 180))],
                total_J=math.fsum(r["work_J"] for r in cells.values()))


def study(rows, bins=8, allocation=2, strip_order=6, details=False):
    capture = {}
    compare({"path": rows}, bins=bins, allocation=allocation, strip_order=strip_order,
            cuts_m=(1e-5, 2e-5, 3e-5), plate_capture=capture, work_moments=True, chord_inputs=True)
    return summarize(capture["path"],details=details)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path")
    parser.add_argument("--bins", type=int, default=8)
    parser.add_argument("--allocation", type=int, default=2)
    parser.add_argument("--strip-order", type=int, default=6)
    parser.add_argument("--details",action="store_true")
    args = vars(parser.parse_args())
    with open(args.pop("path")) as file:
        print(json.dumps(study(json.load(file), **args), allow_nan=False))
