"""All eight shared-edge timing checks on the previously used sixth pulse."""
import argparse
import json
from math import isfinite

import numpy as np

from .base_probe_wave_clock import integral, margin, modes
from .base_probe_wave_transfer import SIXTH


def study(n=48, edge_us=50., cells=512, common=False):
    if not isfinite(edge_us) or edge_us < 0 or (edge_us > 4000 if common else edge_us >= 250):
        raise ValueError("need ordered edges entirely within the drive")
    if type(cells) is not int or cells < 2 or cells % 2:
        raise ValueError("positive even grid count required")
    omega, coeff = modes(n)
    knots = np.array(SIXTH.edges_ms)/1000
    sizes = np.abs(SIXTH.acc_tenths)/10
    impulse = (sizes[1:]+sizes[:-1]) @ np.diff(SIXTH.times_ms)/2000
    # Four possible doubled echoes through 40 ms.
    speed = float(impulse*(np.sum(abs(coeff))+9))
    offsets = np.linspace(-edge_us, edge_us, cells+1)*1e-6
    opening = np.zeros_like(offsets)
    start = np.zeros_like(offsets)
    gates = []
    for a, b in zip(knots, knots[1:]):
        end = integral(b+offsets, omega, coeff)
        gates.append(margin(a, b, opening, offsets, start, end, speed, common))
        opening, start = offsets, end
    # One violating pair suffices. Complete it to a valid schedule,
    # reusing every interior edge as the start of the following gate.
    worst = max(range(len(gates)), key=lambda k: max(
        r["sampled_margin_m_s"] for r in gates[k]["rows"]))
    witness = max(gates[worst]["rows"], key=lambda r: r["sampled_margin_m_s"])
    schedule = np.zeros_like(knots)
    if common:
        schedule[1:] = witness["closing_us"]
    else:
        schedule[worst:worst+2] = witness["opening_us"], witness["closing_us"]
    actual = knots+schedule*1e-6
    area = integral(actual, omega, coeff)
    status = ("exceeded" if any(g["status"] == "exceeded" for g in gates) else
              "within" if all(g["status"] == "within" for g in gates) else "unresolved")
    return dict(n=n, edge_us=edge_us, cells=cells, common=common, gates=gates, status=status,
                largest_sampled_margin_gate=worst+1, offsets_us=schedule.tolist(),
                schedule_errors_m=(np.diff(area)/np.diff(actual)).tolist())


def survey(max_n, edge_us, cells=128, common=False):
    """Check each count in ascending order without assuming monotonicity."""
    if type(max_n) is not int or max_n < 1:
        raise ValueError("positive maximum line count required")
    unresolved = []
    failed = []
    for n in range(1, max_n+1):
        row = study(n, edge_us, cells, common)
        if row["status"] == "within":
            return dict(first_within=row, minimum_n=None if unresolved else n,
                        unresolved=unresolved, failed=failed)
        if row["status"] == "unresolved":
            unresolved.append(n)
        else:
            failed.append(dict(n=n, offsets_us=row["offsets_us"],
                               errors_m=row["schedule_errors_m"]))
    return dict(first_within=None, minimum_n=None, unresolved=unresolved, failed=failed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=48)
    parser.add_argument("--edge-us", type=float, nargs="+", default=[0., 50.])
    parser.add_argument("--cells", type=int, default=512)
    parser.add_argument("--common", action="store_true")
    parser.add_argument("--survey", action="store_true", help="start at one and search through n")
    args = parser.parse_args()
    evaluate = survey if args.survey else study
    for edge in args.edge_us:
        print(json.dumps(evaluate(args.n, edge, args.cells, args.common), allow_nan=False))
