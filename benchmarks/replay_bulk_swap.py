"""Exchange bulk stiffness only, leaving loads and downstream solves local."""
import argparse
import json
from pathlib import Path
from unittest.mock import patch

from scipy.sparse import csr_matrix

from benchmarks.replay_stiffness import capture
from os_physics import solid
from os_physics.field_changes import compare
from os_physics.project import loads, run
from os_physics.study import read


def exchange(local, other, mode):
    for key in ("analysis", "nodes", "cells", "calls"):
        if local[key] != other[key]:
            raise ValueError("incompatible bulk "+key)
    a, b = ({(i,j): v for i,j,v in row["entries"]} for row in (local, other))
    if mode == "control":
        return a
    if mode == "support":
        return {k: a.get(k, b[k]) for k in b}
    if mode == "shared":
        return {k: b.get(k, a[k]) for k in a}
    if mode == "both":
        return b
    raise ValueError("unknown swap")


def audit(data, other):
    local = capture(data)
    assemble = solid._assemble

    def solve(mode):
        calls = 0
        entries = exchange(local, other, mode)

        def swap(*args, **kwargs):
            nonlocal calls
            x, k, *rest = assemble(*args, **kwargs)
            calls += 1
            coo = k.tocoo()
            original = sorted(zip(coo.row.tolist(), coo.col.tolist(), coo.data.tolist()))
            if x.tolist() != local["nodes"] or original != local["entries"]:
                raise ValueError("changed assembly during swap")
            rows, cols = zip(*entries)
            replaced = csr_matrix((list(entries.values()), (rows, cols)), shape=k.shape)
            return x, replaced, *rest

        with patch.object(solid, "_assemble", swap):
            fields = run(data["case"], data["analysis"])
        if calls != local["calls"]:
            raise ValueError("assembly count changed during swap")
        return fields

    baseline = run(data["case"], data["analysis"])

    def summarize(fields):
        return dict(changed_from_archive=sum(row["count"] for row in compare(data["fields"], fields)),
                    changed_from_local=sum(row["count"] for row in compare(baseline, fields)),
                    readings={key: read(fields, key) for key in data["readings"]})

    results = dict(native=summarize(baseline))
    for mode in ("control", "support", "shared", "both"):
        try:
            results[mode] = summarize(solve(mode))
        except (ValueError, RuntimeError, ArithmeticError) as exc:
            results[mode] = dict(unresolved=str(exc))
    return results


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("other", type=Path)
    args = p.parse_args()
    print(json.dumps(audit(loads(args.project.read_text()), loads(args.other.read_text())),
                     allow_nan=False))
