"""Isolate factorization, triangular solve and input differences at a guide knot."""
import argparse
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np
import scipy
from scipy.linalg import cho_factor, cho_solve, solve_triangular

from os_physics import _guide_ritz as ritz, _guide_stress as stress, solve, stop_guide, stop_guide_path


def capture(case):
    """Save the first elasticity solve and first projection of the actual run."""
    model = {"stop_guide": stop_guide, "stop_guide_path": stop_guide_path}[case["kind"]]
    data = dict(case=np.array(json.dumps(case, sort_keys=True)))
    qr = np.linalg.qr

    def factor(matrix):
        c, lower = cho_factor(matrix)
        if lower:
            raise ValueError("expected upper Cholesky factor")
        if "K" not in data:
            data.update(K=matrix.copy(), U=np.triu(c))
        return c, lower

    def solution(factors, rhs):
        x = cho_solve(factors, rhs)
        if "X" not in data:
            data.update(B=rhs.copy(), X=x.copy())
        return x

    def orthogonal(matrix, mode):
        q, r = qr(matrix, mode=mode)
        data.update(M=matrix.copy(), Q=q.copy(), R=r.copy())
        return q, r

    def space(*args):
        x, scale, remainder = stress.space(*args)

        def apply(values):
            residual = remainder(values)
            if "d" not in data:
                data.update(d=values.copy(), residual=residual.copy())
            return residual
        return x, scale, apply

    with patch.object(ritz, "cho_factor", factor), patch.object(ritz, "cho_solve", solution), \
            patch.object(np.linalg, "qr", orthogonal), patch.object(model, "space", space):
        solve(case)
    return data


def _projection(m, q, r, d):
    return d-m @ solve_triangular(r, q.T @ d)


def _diagnostics(k, x, b, m, d, residual):
    # Check the matrix as read by upper Cholesky, not the unused triangle.
    k = (np.triu(k)+np.triu(k, 1).T).astype(np.longdouble)
    x, b, m, d, residual = (v.astype(np.longdouble) for v in (x, b, m, d, residual))

    def ratio(num, den):
        if np.any((den == 0.) & (num != 0.)):
            raise ArithmeticError("nonzero error with zero scale")
        return float(np.max(num/np.where(den, den, 1.)))

    scale = abs(k).sum(axis=1).max()*abs(x).max(axis=0)+abs(b).max(axis=0)
    return dict(max_relative_residual=ratio(abs(k @ x-b).max(axis=0), scale),
                relative_stationarity=ratio(abs(m.T @ residual).max(), abs(m).sum(axis=0).max()*abs(d).max()))


def compare(data, ref):
    if set(data) != set(ref) or ref["case"] != data["case"]:
        raise ValueError("use the same guide case and revision")
    for name, value in data.items():
        if ref[name].shape != value.shape:
            raise ValueError(f"unexpected shape for {name}")

    def delta(key, value):
        base = ref[key]
        return dict(count=int(np.count_nonzero(value != base)), max_abs=float(abs(value-base).max()))

    k, b, m, d = (ref[key] for key in ("K", "B", "M", "d"))
    factor = cho_factor(k)
    x = cho_solve(factor, b)
    q, r = np.linalg.qr(m, mode="reduced")
    residual = _projection(m, q, r, d)
    # Canonicalize signs for factor comparison only.
    sign = np.sign(np.diag(r))*np.sign(np.diag(ref["R"]))
    return dict(native={name: delta(name, data[name]) for name in ("K", "B", "X", "M", "d", "residual")},
                common_input=dict(U=delta("U", np.triu(factor[0])), X=delta("X", x),
                                  Q=delta("Q", q*sign), R=delta("R", r*sign[:, None]),
                                  residual=delta("residual", residual)),
                common_factor=dict(X=delta("X", cho_solve((ref["U"], False), b)),
                                   residual=delta("residual", _projection(m, ref["Q"], ref["R"], d))),
                longdouble_bits=np.finfo(np.longdouble).nmant+1,
                common_checks=_diagnostics(k, x, b, m, d, residual))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    options = parser.add_mutually_exclusive_group(required=True)
    options.add_argument("--save", type=Path)
    options.add_argument("--compare", type=Path)
    args = parser.parse_args()
    data = capture(json.loads(args.case.read_text()))
    if args.save:
        with args.save.open("xb") as file:
            np.savez(file, **data)
    with np.load(args.save or args.compare, allow_pickle=False) as source:
        result = compare(data, dict(source))
    print(json.dumps(dict(numpy=np.__version__, scipy=scipy.__version__, **result), allow_nan=False))


if __name__ == "__main__":
    main()
