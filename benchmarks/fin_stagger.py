"""Project missed refreshes for an independent periodic clock at each channel."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from .fin_causal import records
from .fin_updates import read
from os_physics.refresh_period import _data, _paths, shared


def slowest(edges, optional):
    edges, allowed, bits = _data(edges, optional)
    if len(allowed) == edges:
        return dict(period_sup_s=None)
    for p in range(1, edges+1):
        path = min(_paths(edges, allowed, bits, p), default=None, key=lambda item: item[0])
        if path is not None:
            best, _, witness = path
            return dict(period_sup_s=float(best/(5*(best-1))) if best > 1 else None,
                        spacing_inf=str(best), limiting_misses=witness or [])


def channels(rows, fixed):
    for column in zip(*rows):
        optional = [i for i, (a, b) in enumerate(zip(column, column[1:]), 1)
                    if abs(a-b) <= (0 if fixed else 1)]
        yield len(column)-1, optional


def scan(rows, fixed=False):
    return [slowest(*row) for row in channels(rows, fixed)]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("first", type=Path)
    p.add_argument("second", type=Path)
    p.add_argument("--fixed", action="store_true")
    p.add_argument("--shared", action="store_true")
    p.add_argument("--emit", action="store_true")
    args = p.parse_args()
    records(args.first, args.second)
    runs = [read(path) for path in (args.first, args.second)]
    if args.emit:
        channels_K = {f"run{i}_TC{j}": [(27315+t)/100 for t in column]
                      for i, run in enumerate(runs, 1) for j, column in enumerate(zip(*run), 1)}
        print(json.dumps(dict(kind="refresh_period", interval_s=.2, channels_K=channels_K,
                              error_K=0 if args.fixed else .005,
                              source="Tomanek & Stutts v1, doi:10.17632/sbcf36976g.1, CC BY 4.0. "
                                     "Scored 50ss1 and 50ss2 excesses shifted by 273.15 K for differences.")))
    elif args.shared:
        print(json.dumps(shared([row for run in runs for row in channels(run, args.fixed)])))
    else:
        print(json.dumps([scan(run, args.fixed) for run in runs]))
