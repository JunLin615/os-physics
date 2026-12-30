"""Probe strict rank decisions on the same whitened sensor matrix."""
import argparse
import json
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy import linalg

from benchmarks.replay_cluster import snapshot
from benchmarks.replay_leakage import audit
from os_physics.project import loads


def spectra(a, cvxopt=False):
    # Request vectors as in the fitting code. Values-only drivers can differ.
    result = {"numpy": np.linalg.svd(a, full_matrices=False)[1]}
    for driver in ("gesdd", "gesvd"):
        result["scipy_"+driver] = linalg.svd(a, full_matrices=False, lapack_driver=driver)[1]
    if cvxopt:
        from cvxopt import matrix, lapack
        m, n = a.shape
        k = min(m, n)
        s = matrix(0., (k, 1))
        lapack.gesvd(matrix(a), s, "S", "S", matrix(0., (m, k)), matrix(0., (k, n)))
        result["cvxopt_gesvd"] = np.asarray(s).ravel()
    return result


def probe(matrix, rtol, cvxopt=False):
    a = np.asarray(matrix, float)
    if (a.ndim != 2 or not a.size or not np.isfinite(a).all()
            or not 0 < rtol < 1 or not np.any(a)):
        raise ValueError("need a finite nonzero matrix and relative cutoff in (0,1)")
    values = spectra(a, cvxopt)
    ctx = mp.mp.clone()
    ctx.dps = 80
    ref = list(ctx.svd_r(ctx.matrix(a.tolist()), compute_uv=False))
    # Probe adjacent binary64 cutoffs around the weakest returned direction.
    # For wide arrays even full row rank cannot resolve every target.
    cuts = {float(rtol)}
    for s in [ref, *values.values()]:
        ratio = float(s[-1]/s[0])
        cuts.update(float(x) for x in (np.nextafter(ratio, 0), ratio,
                                        np.nextafter(ratio, 1)) if 0 < x < 1)
    rows = []
    for cut in sorted(cuts):
        ranks = {key: int(np.sum(s > s[0]*cut)) for key, s in values.items()}
        ranks["mp80"] = sum(x > ref[0]*ctx.mpf(cut) for x in ref)
        rows.append(dict(cutoff=cut, nominal=cut == rtol, ranks=ranks,
                         disagreement=len(set(ranks.values())) > 1))
    return dict(targets=a.shape[1], singular_values={k: v.tolist() for k,v in values.items()},
                reference=[ctx.nstr(x, 80) for x in ref], decisions=rows)


def compare(frozen, cvxopt=False):
    case = frozen["case"]
    return {key: probe(np.array(row["whitened"])[:, case["target"]], case["rank_rtol"], cvxopt)
            for key, row in frozen["layouts"].items()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--project", type=Path)
    source.add_argument("--frozen", type=Path)
    parser.add_argument("--cvxopt", action="store_true")
    args = parser.parse_args()
    if args.project:
        case = loads(args.project.read_text())["case"]
        result = dict(case=case, layouts=audit(snapshot(case)))
    else:
        result = compare(loads(args.frozen.read_text()), args.cvxopt)
    print(json.dumps(result, allow_nan=False))
