"""Compare additional sets of measurements at an existing local optimum."""
import numpy as np


def compare(designs, training, jac, future, scale, rtol, atol):
    from .identify import _correlation, _number, _whiten
    if not isinstance(designs, list) or not designs:
        raise ValueError("designs must be a nonempty list")
    results = {}
    train, train_blocks = training
    for spec in designs:
        if not isinstance(spec, dict) or set(spec)-{"correlation"} != {"name", "rows"}:
            raise ValueError("each design needs name and rows")
        name, rows = spec["name"], spec["rows"]
        if not isinstance(name, str) or not name.strip() or name in results:
            raise ValueError("give each design a unique nonempty name")
        if not isinstance(rows, list) or not rows:
            raise ValueError("each design needs at least one measurement")
        indices = []
        for row in rows:
            if (not isinstance(row, dict) or set(row)-{"shared"} != {"index", "sigma"}
                    or type(row["index"]) is not int or not 0 <= row["index"] < len(future)
                    or not _number(row["sigma"]) or row["sigma"] <= 0):
                raise ValueError("design rows require a forecast index and positive finite sigma")
            shared = row.get("shared", {})
            if not isinstance(shared, dict) or not all(
                    isinstance(k, str) and k.strip() and _number(v) for k, v in shared.items()):
                raise ValueError("shared needs named finite sensor loadings")
            indices.append(row["index"])

        # Rewhiten the augmented stack. The same offset name across existing
        # and proposed instruments means one latent error, even across units.
        joint = train + rows
        blocks = list(train_blocks)
        chol = _correlation(spec, len(rows))
        if chol is not None:
            blocks.append((slice(len(train), len(joint)), chol))
        stack = _whiten(np.vstack((jac, future[indices])), joint, blocks)
        sources = sorted({k for r in joint for k in r.get("shared", {})})
        if sources:
            load = np.array([[r.get("shared", {}).get(k, 0.) for k in sources] for r in joint])
            u, s, _ = np.linalg.svd(_whiten(load, joint, blocks), full_matrices=False)
            stack += u @ ((1/np.hypot(1., s)-1)[:, None]*(u.T @ stack))

        _, s, vt = np.linalg.svd(stack, full_matrices=False)
        rank = int(np.count_nonzero(s > max(atol, rtol*s[0])))
        result = dict(rank=rank, singular_values=s.tolist(), parameter_std=None, forecast_covariance=None)
        if rank == len(scale):
            factor = vt.T/s
            result["parameter_std"] = (scale*np.linalg.norm(factor, axis=1)).tolist()
            effects = future @ factor
            result["forecast_covariance"] = (effects @ effects.T).tolist()
        results[name] = result
    return results
