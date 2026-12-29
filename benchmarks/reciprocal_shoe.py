"""Re-solve a synthetic moving shoe including centroid stress heat."""
import argparse
import json

import numpy as np

from os_physics import solve
from .front_audit import request


def coupled(width=2, steps=4, depth=2):
    data = request(width, steps, depth)
    data["thermal"]["stop_feedback"]["reversible_tolerance_W"] = 1e-10
    return data


def comparison(width=2, steps=4, depth=2):
    a, b = [solve(make(width, steps, depth))["fields"] for make in (request, coupled)]
    old, new = [[r["stop_feedback"] for r in f["intervals"]] for f in (a, b)]
    return dict(width=width, steps=steps, depth=depth,
                reversible_J=sum(r["reversible_J"] for r in new),
                bath_change_J=sum(v["heat_J"]-u["heat_J"] for u, v in zip(old, new)),
                peak_change_K=float(np.max(abs(np.array(a["history_K"])-b["history_K"]))),
                end_force_change_N=new[-1]["compression_N"]-old[-1]["compression_N"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    if parser.parse_args().emit:
        print(json.dumps(coupled()))
    else:
        for args in [(1, 4), (2, 4), (2, 8), (4, 4)]:
            print(json.dumps(comparison(*args)))
