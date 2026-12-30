"""Release midpoint and parity constraints at common moving-prism watts."""
import argparse
import json

import numpy as np

from .feedback_solid_dual_clip import search, paired, symmetric_prism
from .feedback_solid_moving_odd import scan, basis


def brackets(rows, watts):
    """Use adjacent samples only, preserving isolated equalities."""
    for i, row in enumerate(rows):
        if "unresolved" in row:
            continue
        a = row["incident_W"]
        if a == watts:
            yield i, i, 0.
        if i+1 == len(rows) or "unresolved" in rows[i+1]:
            continue
        b = rows[i+1]["incident_W"]
        if min(a, b) < watts < max(a, b):
            yield i, i+1, (watts-a)/(b-a)


def release(source, watts, skew=.25):
    if not 0 < watts < np.inf or not 0 <= skew < np.inf:
        raise ValueError("positive watts and nonnegative perturbation required")
    n, depth, order = source["n"], source["depth"], source["order"]
    case = symmetric_prism(n, depth)
    nodes = np.array(source["active_nodes"])
    x = np.array(case["structure"]["nodes_m"])
    _, _, odd = basis(x[nodes])
    # Perturb every reflected pair. Diagonal nodes keep the midpoint guess.
    direction = odd.sum(axis=1)*np.sqrt(2.)
    starts, details = [], []
    rows = source["rows"]
    for i, j, w in brackets(rows, watts):
        left, right = np.array(rows[i]["active_rise_K"]), np.array(rows[j]["active_rise_K"])
        for amplitude in ((0., -skew, skew) if skew else (0.,)):
            seed = np.full(len(x), 300.)
            seed[nodes] += (1-w)*left+w*right+amplitude*direction
            starts.append(seed)
            details.append(dict(samples=[i, j], fraction=w, skew_K=amplitude))
    result = search(n, depth, order, watts, (), nodal_seeds=starts, case=case, lighting=paired(case))
    for row, detail in zip(result["trials"], details, strict=True):
        row.update(detail)
        row.pop("extension_error_K", None)
    if not starts:
        result["unresolved"] = "no sampled crossing"
    for candidate in result["candidates"]:
        d = np.array(candidate["temperature_K"])[nodes]-300.
        candidate["odd_norm_K"] = float(np.linalg.norm(odd.T @ d))
    return dict(source=source, released=result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=6)
    parser.add_argument("--depth", type=int, default=4)
    parser.add_argument("--order", type=int, default=3)
    parser.add_argument("--rises", type=float, nargs="+", default=[8., 9., 12., 13., 16., 17.])
    parser.add_argument("--watts", type=float, default=2.8)
    parser.add_argument("--skew", type=float, default=.25)
    args = parser.parse_args()
    result = scan(args.n, args.depth, args.order, args.rises)
    print(json.dumps(release(result, args.watts, args.skew), allow_nan=False))
