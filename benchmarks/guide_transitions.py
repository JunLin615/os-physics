"""Localize required changes between engaged and inactive regions."""
import json
from .guide_panels import study


def transitions(order, depth, negative):
    config = dict(cuts=[], weights=[1], depth=depth, include_fronts=True)
    data = study(order, cuts=("3/8", "5/8"), shared=True, strips=config,
                 ratios=[(1, k) for k in negative])
    for row in data["cases"]:
        yield dict(order=order, depth=depth, minus=negative, slope=row["slope"],
                   intervals=[s["mixed_intervals"] for s in row["strips"]])


if __name__ == "__main__":
    for pattern in (("1/2", 1, 2), (2, 1, "1/2")):
        for case in transitions(8, 6, pattern):
            print(json.dumps(case, default=str), flush=True)
