"""Check a tilt limit against saved default fixture_refine JSON lines."""
import argparse
from itertools import product
import json
import math
import sys


def assess(groups, limit_nrad):
    """Envelope over the specified factorial study, not a continuum bound."""
    if not math.isfinite(limit_nrad) or limit_nrad < 0:
        raise ValueError("need a nonnegative absolute tilt limit")
    remaining = set(product(("Q2", "P2"), (0., 1000.), (1,2), (1,2), (0,1)))
    failures, solved = [], {}
    for group in groups:
        method, seed = group["method"], group["start_Pa"]
        key, levels = {"Q2": ("curve_order", (6,12)), "P2": ("depth", (2,3))}[method]
        for row in group["rows"]:
            point = method, seed, row["plane"], row["layers"], levels.index(row[key])
            if point not in remaining:
                raise ValueError("unexpected or repeated default study point")
            remaining.remove(point)
            expected = (-17.21-seed/1000 if seed else 0.) if method == "Q2" else seed
            if row["start_nm" if method == "Q2" else "initial_Pa"] != expected:
                raise ValueError("inconsistent pressure start")
            if (row["gap_nm"], row["bath_K"], row["modulus_slope_per_K"]) != (17.21,299.02,-.002):
                raise ValueError("mixed physical conditions")
            if "unresolved" in row:
                failures.append(dict(point=point, reason=row["unresolved"]))
                continue
            value = row["tilt_rad"]*1e9
            if not math.isfinite(value):
                raise ValueError("nonfinite tilt")
            solved[point] = value
    rows = []
    for method, p, z, level in product(("Q2", "P2"), (1,2), (1,2), (0,1)):
        a, b = (solved.get((method, seed, p, z, level)) for seed in (0., 1000.))
        rows.append(dict(method=method, plane=p, layers=z, integration_index=level,
                         tilt_nrad=[a,b], start_change_nrad=None if None in (a,b) else b-a,
                         margins_nrad=[None if v is None else limit_nrad-abs(v) for v in (a,b)]))
    sides = {abs(v) <= limit_nrad for v in solved.values()}
    return dict(limit_nrad=limit_nrad, complete=not remaining and not failures,
                missing=sorted(remaining), failures=failures, rows=rows,
                observed_disagreement=len(sides) == 2)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit-nrad", required=True, type=float)
    print(json.dumps(assess(map(json.loads, sys.stdin), parser.parse_args().limit_nrad),
                     allow_nan=False))
