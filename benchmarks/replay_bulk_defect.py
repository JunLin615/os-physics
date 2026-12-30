"""Whole bulk stiffness defect, including entries absent in both replays."""
import argparse
from fractions import Fraction as Q
from itertools import product
import json
from math import inf, nextafter
from pathlib import Path

from benchmarks.replay_stiffness import capture, exact
from os_physics.project import loads


def upward(q):
    x = float(q)
    return nextafter(x, inf) if Q(x) < q else x


def audit(a, b):
    for key in ("analysis", "nodes", "cells", "calls"):
        if a[key] != b[key]:
            return dict(unresolved="mismatch in "+key)
    old, new = ({(i, j): Q(v) for i, j, v in r["entries"]} for r in (a, b))
    entries = set(old) | set(new)
    for dofs, _ in a["cells"]:
        entries.update(product(dofs, repeat=2))
    truth = exact(a, sorted(entries))
    groups = dict(omitted=[], support=[], equal=[], changed=[])
    for key in truth:
        if key not in old and key not in new:
            groups["omitted"].append(key)
        elif key not in old or key not in new:
            groups["support"].append(key)
        elif old[key] == new[key]:
            groups["equal"].append(key)
        else:
            groups["changed"].append(key)

    def summary(keys):
        def defect(matrix):
            rows = {}
            for i, j in keys:
                error = abs(matrix.get((i, j), 0)-truth[i, j])
                rows[i] = rows.get(i, 0)+error
            peak = max(rows.values(), default=Q(0))
            return dict(row_sum_upper_N_m=upward(peak),
                        worst_dof=next((i for i in rows if rows[i] == peak), None) if peak else None)
        return dict(entries=len(keys), exact_nonzero=sum(bool(truth[k]) for k in keys),
                    stored=defect(old), current=defect(new))

    return dict(analysis=a["analysis"], all_entries=summary(truth),
                groups={k: summary(v) for k, v in groups.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("reference", type=Path)
    args = parser.parse_args()
    print(json.dumps(audit(loads(args.reference.read_text()), capture(loads(args.project.read_text()))),
                     allow_nan=False))
