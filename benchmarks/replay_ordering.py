"""Separate structural zeros, ordering and coefficient changes in a free solve."""
import argparse
import json
from pathlib import Path

from mpmath import mp
import numpy as np
from scipy.sparse import csc_matrix, diags
from scipy.sparse.linalg import splu

from benchmarks.replay_bulk_swap import exchange
from benchmarks.replay_stiffness import capture
from os_physics import solid
from os_physics.project import loads


def inspect(a, b, load, digits=60):
    """Freeze a physical RHS and compare scaled matrices with a union pattern."""
    if type(digits) is not int or digits < 30:
        raise ValueError("use at least 30 reference digits")
    if (a.shape != b.shape or load.shape != (a.shape[0],) or not load.size
            or a.shape[0] != a.shape[1]):
        raise ValueError("use compatible square operators and one load")
    if not np.array_equal(a.diagonal(), b.diagonal()) or min(a.diagonal()) <= 0:
        raise ValueError("require identical positive diagonals")
    scale = 1/np.sqrt(a.diagonal())
    d = diags(scale)
    first, second = [(d @ m @ d).tocsc() for m in (a, b)]
    rows, cols = zip(*sorted(set(zip(*first.nonzero())) | set(zip(*second.nonzero()))))

    def union(m):
        return csc_matrix((np.asarray(m[list(rows), list(cols)]).ravel(), (rows, cols)),
                          shape=m.shape)

    ctx = mp.clone()
    ctx.dps = digits
    ref = [ctx.lu_solve(ctx.matrix(m.toarray().tolist()), ctx.matrix(load.tolist()))
           for m in (a, b)]
    output = dict(free=len(load), digits=digits,
                  coefficient_shift_m=float(ctx.norm(ref[1]-ref[0], ctx.inf)), orderings={})
    for order in ("MMD_AT_PLUS_A", "NATURAL"):
        runs = {}
        for name, m, index in (("first", first, 0), ("first_union", union(first), 0),
                               ("second_union", union(second), 1), ("second", second, 1)):
            lu = splu(m, permc_spec=order, diag_pivot_thresh=0, options={"SymmetricMode":True})
            u = scale*lu.solve(scale*load)
            error = ctx.norm(ctx.matrix(u.tolist())-ref[index], ctx.inf)
            runs[name] = dict(stored=m.nnz, columns=lu.perm_c.tolist(), rows=lu.perm_r.tolist(),
                              displacement_m=u.tolist(), error_m=float(error))
        def shift(left, right):
            return float(max(abs(np.array(runs[left]["displacement_m"])-runs[right]["displacement_m"])))
        output["orderings"][order] = dict(runs=runs, first_padding_m=shift("first", "first_union"),
                                         second_padding_m=shift("second", "second_union"),
                                         common_pattern_m=shift("first_union", "second_union"),
                                         native_m=shift("first", "second"))
    return output


def audit(data, other, digits=60):
    local = capture(data)
    entries = exchange(local, other, "support")
    case = data["case"]
    s = case["structure"]
    if (data["analysis"] != "solid_gauges" or set(case["states"][-1]) != {"delta_K"}
            or set(s) != {"frame","nodes_m","tetrahedra","materials","material_ids","fixed","order"}
            or any(set(m) != {"E_Pa","nu","alpha_per_K"} for m in s["materials"])):
        raise ValueError("expected fixed isotropic solid_gauges thermal example")
    _, k, f, free, _, _ = solid._assemble(**s, **case["states"][-1])
    rows, cols = zip(*entries)
    swapped = csc_matrix((list(entries.values()), (rows, cols)), shape=k.shape)
    result = inspect(k[free][:, free], swapped[free][:, free], f[free], digits)
    snapshot = solid.solve(**s, **case["states"][-1])
    actual = np.array(snapshot["displacement_m"]+snapshot.get("mid_displacement_m", [])).ravel()
    if actual[free].tolist() != result["orderings"]["MMD_AT_PLUS_A"]["runs"]["first"]["displacement_m"]:
        raise ValueError("local free response does not reproduce the native solve")
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("other", type=Path)
    p.add_argument("--digits", type=int, default=60)
    args = p.parse_args()
    print(json.dumps(audit(loads(args.project.read_text()), loads(args.other.read_text()), args.digits),
                     allow_nan=False))
