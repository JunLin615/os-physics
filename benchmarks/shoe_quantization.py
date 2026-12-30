"""Isolate absolute-temperature rounding in a scalar warm-coupon pressure map."""
import argparse
from fractions import Fraction as F
import json
import math

from .shoe_separatrix import branches, trial


def iterate(tolerance=3e-8, *, binary=True, round_at="none", offset=0., signed=False):
    if round_at not in ("none", "rise", "absolute", "lower_first", "pressure"):
        raise ValueError("choose a rounding stage")
    if not 0 < tolerance < float("inf"):
        raise ValueError("positive finite tolerance required")
    # Decimal design vs exact fractions of the corresponding binary inputs.
    def q(text):
        return F(float(text)) if binary else F(text)

    length, stiffness, young = q(".02"), q("5e12"), q("7e10")
    alpha, gap = q(".00002"), q(".000002")
    resistance = 1/stiffness+length/young
    seed = F(branches()[1]["pressure_Pa"]+offset)
    pressure = seed
    rows = []
    for _ in range(80):
        # Divide storage and boundary heat by the same face area.
        conductance = q(".01")*max(F(0), pressure)
        rise = 20*conductance/(length*10**6+conductance)
        if round_at == "rise":
            rise = F(float(rise))
        if round_at == "lower_first" and not rows:
            rise = F(math.nextafter(float(300+rise), -math.inf))-300
        elif round_at in ("absolute", "lower_first"):
            rise = F(float(300+rise))-300
        excess = alpha*length*rise-gap
        # In separation, the signed indicator uses the free displacement.
        # No contact force deforms the body. Only compression conducts.
        updated = excess/resistance if excess > 0 else (stiffness*excess if signed else F(0))
        if round_at == "pressure":
            updated = F(float(updated))
        delta = updated-pressure
        rows.append(dict(trial_Pa=float(pressure), updated_Pa=float(updated), temperature_K=float(300+rise), change_Pa=float(delta)))
        if abs(delta) <= F(tolerance):
            break
        pressure = updated
    else:
        return dict(unresolved=True, history=rows)
    return dict(first_Pa=rows[0]["change_Pa"], final_K=rows[-1]["temperature_K"],
                iterations=len(rows), history=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tolerance", type=float, default=3e-8)
    parser.add_argument("--offset", type=float, default=0.)
    parser.add_argument("--signed", action="store_true")
    parser.add_argument("--native", action="store_true")
    args = parser.parse_args()
    output = {name: iterate(args.tolerance, round_at=name, offset=args.offset, signed=args.signed)
              for name in ("none", "rise", "absolute", "lower_first", "pressure")}
    output["decimal"] = iterate(args.tolerance, binary=False, offset=args.offset, signed=args.signed)
    if args.native:
        output["native"] = trial(args.tolerance, args.offset)
    print(json.dumps(output, allow_nan=False))
