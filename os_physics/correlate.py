"""Compare observed real mode shapes with a frame or solid model on named channels."""
import argparse
import json
from pathlib import Path

import numpy as np

from . import solve


def _label(value):
    if not isinstance(value, str) or not value.strip():
        raise ValueError("provide nonempty source, frame, mode and channel names")
    return value


def _vector(value, size, name):
    a = np.asarray(value, float)
    if a.shape != (size,) or not np.isfinite(a).all():
        raise ValueError(f"{name} requires {size} finite components")
    return a


def _project(model, channels, modes, tolerance, edges=None):
    if not isinstance(channels, dict) or len(channels) < 2:
        raise ValueError("need at least two named channels")
    nodes = np.asarray(model["nodes_m"], float)
    if edges is not None:
        nodes = np.vstack((nodes, nodes[np.asarray(edges)].mean(axis=1)))
    n, dim = nodes.shape
    projection = np.zeros((len(channels), n, dim))
    offsets = {}
    for i, (name, item) in enumerate(channels.items()):
        _label(name)
        if "taps" in item:
            taps = item["taps"]
            if set(item) != {"direction", "taps"} or not isinstance(taps, list) or not taps:
                raise ValueError(f"{name} requires a direction and nonempty taps")
        else:
            taps = [dict(node=item["node"], point_m=item["point_m"], weight=1.)]
        weights = _vector([t["weight"] for t in taps], len(taps), name)
        if min(weights) < 0 or not np.isclose(weights.sum(), 1., atol=1e-12, rtol=0.):
            raise ValueError(f"{name} needs nonnegative weights summing to one")
        direction = _vector(item["direction"], dim, name)
        if abs(np.linalg.norm(direction) - 1) > 1e-10:
            raise ValueError(f"{name} needs a unit direction")
        offsets[name] = 0.
        for tap, weight in zip(taps, weights/weights.sum()):
            j = tap["node"]
            if type(j) is not int or not 0 <= j < n:
                raise ValueError(f"{name} requires a valid node index")
            point = _vector(tap["point_m"], dim, name)
            offsets[name] = max(offsets[name], float(np.linalg.norm(nodes[j] - point)))
            if offsets[name] > tolerance:
                raise ValueError(f"{name} sensor position differs from model node")
            projection[i, j] += direction*weight
    if np.linalg.matrix_rank(projection.reshape(len(channels), -1)) < 2:
        raise ValueError("need two independent translational channels")
    # Frame's third component is angular, so use only the coordinate dimensions.
    return np.einsum("mnd,cnd->mc", modes[:, :, :dim], projection), offsets


def _contrast_root(cov, fit):
    """Training-first exact LDL for small near-singular sensor covariances."""
    from fractions import Fraction
    from mpmath import mp

    n = len(cov)
    order = list(fit)+[i for i in range(n) if i not in fit]
    root = np.zeros_like(cov)
    ctx = mp.clone()
    ctx.dps = 40
    # Equal independent variances plus a shared term remain of this form
    # after every Schur complement. Check exact equality before specializing.
    if (n > 1 and np.all(cov.diagonal() == cov[0, 0]) and
            np.all(cov[~np.eye(n, dtype=bool)] == cov[0, 1])):
        common = Fraction(float(cov[0, 1]))
        local = Fraction(float(cov[0, 0])) - common
        if local < 0:
            raise ValueError("represented channel_noise must be positive semidefinite")
        for k in range(n):
            pivot = local + common
            if pivot < 0 or (not pivot and common and k+1 < n):
                raise ValueError("represented channel_noise must be positive semidefinite")
            if not pivot:
                if k < len(fit):
                    raise ValueError("training covariance must be positive definite")
                break
            scale = ctx.sqrt(ctx.mpf(pivot.numerator)/pivot.denominator)
            root[order[k], k] = float(scale)
            ratio = common/pivot
            root[order[k+1:], k] = float(scale*ratio.numerator/ratio.denominator)
            common = local*ratio
    else:
        q = [[Fraction(float(cov[i,j])) for j in order] for i in order]
        for i in range(n):
            for j in range(i):
                q[i][j] = q[j][i] = (q[i][j]+q[j][i])/2
        for k in range(n):
            pivot = q[k][k]
            if pivot < 0 or (pivot == 0 and any(q[i][k] for i in range(k+1, n))):
                raise ValueError("represented channel_noise must be positive semidefinite")
            if not pivot:
                if k < len(fit):
                    raise ValueError("training covariance must be positive definite")
                continue
            scale = ctx.sqrt(ctx.mpf(pivot.numerator)/pivot.denominator)
            for i in range(k, n):
                ratio = q[i][k]/pivot
                root[order[i], k] = float(scale*ratio.numerator/ratio.denominator)
                if i > k:
                    for j in range(k+1, i+1):
                        q[i][j] -= ratio*q[j][k]
    lower = root[order[:len(fit)], :len(fit)]
    if np.any(lower.diagonal() <= 0):
        raise ValueError("unresolved training scale")
    return lower, root


def _channel_noise(noise, channels, fit):
    """Reorder a raw amplitude covariance and whiten only the training block."""
    if not isinstance(noise, dict) or set(noise) != {"channels", "covariance"}:
        raise ValueError("channel_noise needs channels and covariance")
    order = noise["channels"]
    if not isinstance(order, list) or len(order) != len(channels) or set(order) != channels.keys():
        raise ValueError("channel_noise must name each channel once")
    cov = np.asarray(noise["covariance"], float)
    if (cov.shape != (len(order), len(order)) or not np.isfinite(cov).all()
            or not np.allclose(cov, cov.T, rtol=1.e-12, atol=0)):
        raise ValueError("channel_noise needs a finite symmetric covariance")
    ids = [order.index(k) for k in channels]
    cov = cov[np.ix_(ids, ids)]
    # Preserve nearly common-mode cancellation by acting on the square root.
    scale = np.sqrt(np.maximum(np.diag(cov), 0.))
    if np.any(scale <= 0):
        raise ValueError("positive noise variances required")
    normalized = cov/scale[:, None]/scale[None, :]
    vals, vecs = np.linalg.eigh(.5*(normalized+normalized.T))
    if vals[0] < -1.e-12:
        raise ValueError("channel_noise must be positive semidefinite")
    if vals[0] <= np.sqrt(np.finfo(float).eps)*vals[-1]:
        return _contrast_root(cov, fit)
    try:
        lower = np.linalg.cholesky(normalized[np.ix_(fit, fit)])
    except np.linalg.LinAlgError as exc:
        raise ValueError("training covariance must be positive definite") from exc
    return scale[fit, None]*lower, scale[:, None]*vecs*np.sqrt(np.maximum(vals, 0.))


def _compare(group, predicted, measured, channels, freq, cluster):
    indices, names = group["predicted"], group["observed"]
    held = group.get("holdout", [])
    if (not isinstance(indices, list) or not isinstance(names, list)
            or not indices or len(indices) != len(names)
            or any(type(i) is not int or not 0 <= i < len(freq) for i in indices)
            or any(n not in measured for n in names)
            or len(set(names)) != len(names) or len(set(indices)) != len(indices)):
        raise ValueError("select equal nonempty sets of distinct predicted and observed modes")
    if any(abs(freq[j] - freq[i]) <= cluster for i in indices
           for j in range(len(freq)) if j not in indices):
        raise ValueError("include the whole predicted cluster or revise cluster_Hz")
    if (not isinstance(held, list) or len(set(held)) != len(held)
            or not set(held) < channels.keys()):
        raise ValueError("holdout must leave training channels and use distinct channel names")
    cutoff = float(group["rank_rtol"])
    if not 0 < cutoff < 1:
        raise ValueError("rank_rtol must lie between zero and one")
    fit = [i for i, name in enumerate(channels) if name not in held]
    check = [list(channels).index(name) for name in held]
    a = predicted[indices].T
    b = np.stack([measured[n] for n in names], axis=1)
    # Normalize observations only on fitting channels. Preserve the solver's
    # modal scaling so orthogonal rotations leave prediction singular values fixed.
    scales = np.max(abs(b[fit]), axis=0)
    b = b / np.where(scales > 0, scales, 1)

    lower = None
    if "channel_noise" in group:
        lower, noise_factor = _channel_noise(group["channel_noise"], channels, fit)

    def basis(x):
        data = x[fit] if lower is None else np.linalg.solve(lower, x[fit])
        u, s, vt = np.linalg.svd(data, full_matrices=False)
        rank = int(np.sum(s > cutoff * s[0]))
        return u[:, :rank], s, vt

    p, s, vt = basis(a)
    q, t, _ = basis(b)
    result = dict(predicted=indices, observed=names, holdout=held, rank_rtol=cutoff,
                  predicted_rank=p.shape[1], observed_rank=q.shape[1],
                  predicted_singular_values=s.tolist(), observed_singular_values=t.tolist(),
                  principal_rad=None, holdout_error=None, status="rank_deficient")
    if min(p.shape[1], q.shape[1]) < len(names):
        return result
    # Singular values of the orthogonal residual are sines of the angles.
    # atan2 retains resolution at both parallel and orthogonal limits.
    cos = np.linalg.svd(p.T @ q, compute_uv=False)
    sin = np.linalg.svd(q - p @ (p.T @ q), compute_uv=False)[::-1]
    result.update(principal_rad=np.arctan2(sin, cos).tolist(),
                  status="saturated" if len(fit) == len(names) else "resolved")
    if held:
        transfer = (a[check] @ vt.T / s) @ p.T
        if lower is not None:
            transfer = np.linalg.solve(lower.T, transfer.T).T
            noise = transfer @ noise_factor[fit] - noise_factor[check]
            result["holdout_error_covariance"] = (noise @ noise.T).tolist()
            result["holdout_error_std"] = dict(zip(held, np.linalg.norm(noise, axis=1).tolist()))
        error = transfer @ b[fit] - b[check]
        result["training_channels"] = [list(channels)[i] for i in fit]
        result["holdout_transfer"] = transfer.tolist()
        result["holdout_noise_gain"] = dict(zip(held, np.linalg.norm(transfer, axis=1).tolist()))
        result["holdout_error"] = {
            name: dict(zip(held, row.tolist())) for name, row in zip(names, error.T)}
    return result


def correlate(model, channels, observations, source, frame, min_mac,
              tolerance_m, model_error_Hz, cluster_Hz, subspaces=None):
    """Report candidates without forcing assignments across ambiguous modes."""
    if model["kind"] not in ("frame", "solid_modes"):
        raise ValueError("use frame or solid_modes")
    predicted_source = _label(model["metadata"]["source"])
    if _label(frame) != model.get("frame", model["metadata"].get("frame")):
        raise ValueError("transform observations into the model frame first")
    _label(source)
    limits = _vector([min_mac, tolerance_m, model_error_Hz, cluster_Hz], 4, "limits")
    if limits.min() < 0 or min_mac > 1:
        raise ValueError("use nonnegative limits and MAC in [0,1]")
    if not isinstance(observations, dict) or not observations:
        raise ValueError("provide named observations")
    r = solve(model)
    freq = np.asarray(r["frequency_Hz"])
    if not freq.size:
        raise ValueError("request at least one predicted mode")
    projected, offsets = _project(model, channels, np.asarray(r["mode_shapes"]), tolerance_m, r.get("mid_edges"))
    raw = projected.copy()
    measured = {}
    norms = np.linalg.norm(projected, axis=1)
    visible = norms > 0
    projected[visible] /= norms[visible, None]
    rows = {}
    for name, obs in observations.items():
        _label(name)
        if obs["shape"].keys() != channels.keys():
            raise ValueError(f"{name} requires exactly the mapped channels")
        y = _vector([obs["shape"][key] for key in channels], len(channels), name)
        scale = np.max(abs(y))
        if not scale:
            raise ValueError(f"{name} has a zero observed shape")
        measured[name] = y.copy()
        y /= scale
        f, width = _vector([obs["frequency_Hz"], obs["uncertainty_Hz"]], 2, name)
        if f <= 0 or width < 0:
            raise ValueError(f"{name} needs positive frequency and nonnegative uncertainty")
        delta = freq - f
        mac = np.clip((projected @ y)**2 / (y @ y), 0, 1)
        eligible = visible & (mac >= min_mac) & (abs(delta) <= width + model_error_Hz)
        candidates = np.flatnonzero(eligible).tolist()
        rows[name] = dict(frequency_Hz=float(f), uncertainty_Hz=float(width),
                          error_Hz=delta.tolist(), within_uncertainty=(abs(delta) <= width).tolist(),
                          mac=[float(v) if ok else None for v, ok in zip(mac, visible)],
                          candidates=candidates)
    for row in rows.values():
        choices = row["candidates"]
        status = "ambiguous" if choices else "unmatched"
        if len(choices) == 1:
            j = choices[0]
            shared = any(j in other["candidates"] for other in rows.values() if other is not row)
            clustered = np.count_nonzero(abs(freq - freq[j]) <= cluster_Hz) > 1
            if not shared and not clustered:
                status = "unique_candidate"
        row["status"] = status
    report = dict(frame=frame, source=source, model_source=predicted_source,
                channels=channels, offset_m=offsets, predicted_Hz=freq.tolist(),
                min_mac=min_mac, tolerance_m=tolerance_m, model_error_Hz=model_error_Hz,
                cluster_Hz=cluster_Hz, observations=rows)

    if subspaces is not None:
        if not isinstance(subspaces, dict) or not subspaces:
            raise ValueError("provide named subspaces")
        report["subspaces"] = {
            _label(key): _compare(group, raw, measured, channels, freq, cluster_Hz)
            for key, group in subspaces.items()}
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", type=Path)
    args = parser.parse_args()
    try:
        data = json.loads(args.study.read_text(encoding="utf8"))
        print(json.dumps(correlate(**data), allow_nan=False))
    except (ValueError, TypeError, KeyError, IndexError, ArithmeticError,
            RuntimeError, OSError, AttributeError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
