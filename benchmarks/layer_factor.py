"""Replay a frozen clamp operator and load, recording sparse solve stages."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import splu

from os_physics import _sparse
from .layer_ledger import ledger


def stages(system):
    k = csr_matrix(system["K_N_m"])
    f = np.array(system["force_N"])
    free = np.flatnonzero(system["free"])
    a = k[free][:, free]
    scale = 1/np.sqrt(a.diagonal())
    d = diags(scale)
    matrix = (d @ a @ d).tocsc()
    factor = splu(matrix, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0,
                  options={"SymmetricMode": True})
    rhs = scale*f[free]
    inner = factor.solve(rhs)
    u = np.zeros_like(f)
    u[free] = scale*inner
    if not np.array_equal(u[free], _sparse.factor(a, "frozen clamp")(f[free])):
        raise ArithmeticError("production solve differs")
    w = np.array(system["weight"])
    locked_x = np.flatnonzero(~np.array(system["free"]))[::3]
    value = w[locked_x] @ (k @ u-f)[locked_x]
    replay = dict(system, reading_N=float(value), u_m=u.tolist())
    return dict(scale=scale.tolist(), scaled_K=matrix.toarray().tolist(),
                scaled_rhs=rhs.tolist(), rows=factor.perm_r.tolist(), columns=factor.perm_c.tolist(),
                lower=factor.L.toarray().tolist(), upper=factor.U.toarray().tolist(),
                inner=inner.tolist(), u_m=u.tolist(), reading_N=float(value),
                difference=ledger(system, replay))


def compare(reference, trial):
    result = {}
    for key in reference:
        if key == "difference":
            continue
        a, b = np.asarray(reference[key]), np.asarray(trial[key])
        if a.shape != b.shape:
            raise ValueError("different solve dimensions")
        result[key] = dict(changed=int(np.count_nonzero(a != b)),
                           max_absolute=float(np.max(abs(a-b))))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("--reference", type=Path)
    args = parser.parse_args()
    system = json.loads(args.snapshot.read_text())
    trial = stages(system)
    if args.reference:
        reference = json.loads(args.reference.read_text())
        if reference.pop("snapshot") != system:
            parser.error("reference must use the same frozen snapshot")
        trial = dict(comparison=compare(reference, trial), difference=trial["difference"])
    else:
        trial["snapshot"] = system
    print(json.dumps(trial, allow_nan=False))
