"""Inspect the first scaled sparse solve with a frozen mechanical bulk operator."""
import argparse
from copy import deepcopy
import json
from pathlib import Path
from unittest.mock import patch

from mpmath import mp
import numpy as np

from benchmarks.shoe_first_update import trace
from os_physics import _cut_stop, _sparse
from os_physics.project import loads


def capture(frozen):
    original, factor = _sparse.splu, _cut_stop.factor
    rows = []

    def inspect(a, **kwargs):
        lu = original(a, **kwargs)

        class Observer:
            def __getattr__(self, name):
                return getattr(lu, name)

            def solve(self, rhs):
                value = lu.solve(rhs)
                rows.append(dict(data=a.data.tolist(), indices=a.indices.tolist(),
                                 indptr=a.indptr.tolist(), rows=lu.perm_r.tolist(),
                                 columns=lu.perm_c.tolist(), lower=lu.L.toarray().tolist(),
                                 upper=lu.U.toarray().tolist(), rhs=rhs.tolist(),
                                 scaled_step=value.tolist()))
                return value

        return Observer()

    def instrument(a, hint):
        with patch.object(_sparse, "splu", inspect):
            return factor(a, hint)

    with patch.object(_cut_stop, "factor", instrument):
        local = trace(frozen, swap_bulk=True)
    first = local["solves"][0]
    scale = 1/np.sqrt(np.diag(first["matrix"]))
    # Model preparation and terminal reporting may solve other systems.
    # Identify the first matching scaled equation, not a fixed call number.
    from scipy.sparse import csc_matrix
    for row in rows:
        if row["rhs"] != (scale*first["rhs"]).tolist():
            continue
        a = csc_matrix((row["data"], row["indices"], row["indptr"]),
                       shape=(len(scale), len(scale))).toarray()
        if (scale[:, None]*first["matrix"]*scale).tolist() != a.tolist():
            continue
        if (scale*row["scaled_step"]).tolist() != first["step"]:
            raise ValueError("inconsistent output scaling")
        return dict(row, scale=scale.tolist(), mismatch_Pa=local["mismatch_Pa"])
    raise ValueError("first scaled system not identified")


def evaluate(record):
    """High precision solution of the scaled matrix and of its returned factors."""
    from scipy.sparse import csc_matrix
    ctx = mp.clone()
    ctx.dps = 80
    n = len(record["rows"])
    a = csc_matrix((record["data"], record["indices"], record["indptr"]), shape=(n, n))
    matrix = ctx.matrix(a.toarray().tolist())
    rhs = ctx.matrix(record["rhs"])
    actual = ctx.matrix(record["scaled_step"])
    # Pr A Pc = LU, with original row i moving to perm_r[i], similarly columns.
    factors = ctx.matrix(record["lower"])*ctx.matrix(record["upper"])
    restored = ctx.matrix([[factors[i, j] for j in record["columns"]] for i in record["rows"]])
    direct = ctx.lu_solve(matrix, rhs)
    via_lu = ctx.lu_solve(restored, rhs)

    def norm(v):
        return float(ctx.norm(ctx.diag(record["scale"])*v, ctx.inf))
    return dict(factor_shift_m=norm(via_lu-direct), solve_shift_m=norm(actual-via_lu),
                combined_m=norm(actual-direct),
                scaled_step_mp80=[float(v) for v in direct])


def compare(frozen, other):
    local = capture(frozen)
    same = {key: local[key] == other[key] for key in local}
    if not all(same[k] for k in ("data", "indices", "indptr", "rhs", "scale")):
        return dict(equal=same, unresolved="different scaled system")
    result = dict(equal=same, local=evaluate(local), reference=evaluate(other))
    for name, step in (("local", local["scaled_step"]), ("reference", other["scaled_step"]),
                       ("rounded_mp80", result["local"]["scaled_step_mp80"])):
        case = deepcopy(frozen)
        case["solves"][0]["step"] = (np.asarray(step)*local["scale"]).tolist()
        result[name+"_mismatch_Pa"] = trace(case, 1, swap_bulk=True)["mismatch_Pa"]
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bulk", type=Path)
    parser.add_argument("--reference", type=Path)
    args = parser.parse_args()
    frozen = loads(args.bulk.read_text())
    out = compare(frozen, loads(args.reference.read_text())) if args.reference else capture(frozen)
    print(json.dumps(out, allow_nan=False))
