"""Sixth synthetic holdout: a faster sensor and short gates across reflected arrivals."""
import argparse
import json

import numpy as np

from .base_probe_wave import LIMIT, Pulse, echoes, request, series, solve
from .base_probe_wave_prism import study as prism

SIXTH = Pulse((0, .75, 1.5, 3.25, 5.75, 8, 10.5, 16, 40), (0, -9, 4, 8, 0, -5, 2, 0, 0),
              (0, 4.75, 5.25, 9.5, 14.5, 15.5, 24.5, 26, 36), .00065, 61e-9)


def study():
    exact = echoes(SIXTH)
    check, tail = series(pulse=SIXTH)
    verified = bool(np.max(abs(exact-check)) <= tail)
    rows = []
    for n in (12, 24):
        try:
            row = prism(n, pulse=SIXTH)
        except (ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
            rows.append(dict(cells=[n, 2, 2], unresolved=str(exc)))
            continue
        rows.append(row)
        row["line_checked"] = max(map(abs, row["full_minus_line_m"])) <= 1e-14
        if verified and row["line_checked"]:
            for name in ("full", "reduced"):
                key = name+"_minus_echo_m"
                if key in row:
                    row[name+"_within"] = [abs(x) <= LIMIT for x in row[key]]
    try:
        delta = solve(12, False, pulse=SIXTH)-exact
        tetra = dict(minus_echo_m=delta.tolist(),
                     within=(abs(delta) <= LIMIT).tolist() if verified else None)
    except (ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
        tetra = dict(unresolved=str(exc))
    decisions = rows[0].get("full_within")
    return dict(edges_ms=SIXTH.edges_ms, limit_m=LIMIT, echoes_m=exact.tolist(),
                series_minus_echo_m=(check-exact).tolist(), tail_m=tail, series_checked=verified,
                prism=rows, tetrahedral=tetra,
                primary_within=all(decisions) if decisions is not None else None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true", help="emit the tetrahedral comparator")
    args = parser.parse_args()
    print(json.dumps(request(12, pulse=SIXTH) if args.emit else study(), allow_nan=False))
