"""Global near-peak volumes after field-space bisection."""
import json

from os_physics import solve
from .layer_crossing import crossing_case


def study(n, depth):
    model, _ = crossing_case(n, True)
    del model["stress_points"]
    result = solve(dict(model, peak_bisections=depth))["mechanics"]["stress_extrema"]
    return {key: dict(volume_m3=band["volume_inner_outer_m3"],
                      evaluated=sum(c["evaluated_pieces"] for c in band["candidates"])
                      if depth else None)
            for key, band in result["global_bands"].items()}


if __name__ == "__main__":
    for n in (3, 6):
        for depth in (0, 3, 6, 9):
            print(json.dumps(dict(n=n, depth=depth, bands=study(n, depth)), allow_nan=False),
                  flush=True)
