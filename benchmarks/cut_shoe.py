"""Resolve the P1 pressure front within both equilibrium iterations."""
import json

from os_physics import solve
from .front_audit import request


def case(width=2, steps=4, initial=0., reciprocal=True):
    data = request(width, steps)
    data["anchors"]["shoe"]["stop"]["clip_P1"] = True
    feedback = data["thermal"]["stop_feedback"]
    feedback["initial_Pa"] = initial
    if reciprocal:
        feedback["reversible_tolerance_W"] = 1e-10
    return data


def run(width=2, steps=4, initial=0., reciprocal=True):
    fields = solve(case(width, steps, initial, reciprocal))["fields"]
    rows = [r["stop_feedback"] for r in fields["intervals"]]
    return dict(width=width, steps=steps, initial_Pa=initial,
                heat_J=sum(r["heat_J"] for r in rows),
                reversible_J=sum(r.get("reversible_J", 0.) for r in rows),
                area_mm2=1e6*rows[-1]["active_area_m2"],
                compression_N=rows[-1]["compression_N"],
                iterations=max(len(r["trace_Pa"]) for r in rows))


if __name__ == "__main__":
    for width, steps, initial in [(1, 4, 0.), (2, 4, 0.), (2, 4, 5e7), (2, 8, 0.), (4, 4, 0.)]:
        try:
            print(json.dumps(run(width, steps, initial)))
        except (ValueError, RuntimeError) as exc:
            print(json.dumps(dict(width=width, steps=steps, initial_Pa=initial, unresolved=str(exc))))
