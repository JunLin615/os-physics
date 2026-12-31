"""Minimum RMS affine prediction from a subset of calibrated observations."""
from itertools import combinations

import numpy as np

from .ensemble import _number


def select(spec, readings, draws, probabilities):
    if not isinstance(spec, dict) or set(spec)-{"observed"} != {"target", "channels", "count"}:
        raise ValueError("selection needs target, channels and count")
    target, channels, count = spec["target"], spec["channels"], spec["count"]
    if not isinstance(target, str) or target not in readings:
        raise ValueError("select a target reading path")
    if not isinstance(channels, dict) or type(count) is not int or not 1 <= count <= len(channels):
        raise ValueError("count must select one or more available channels")
    if not all(isinstance(k, str) and k.strip() for k in channels):
        raise ValueError("use named channels")

    names = sorted(channels)
    indices, sigma, shared, units = [], [], {}, {}
    for i, name in enumerate(names):
        row = channels[name]
        if not isinstance(row, dict) or set(row)-{"calibration"} != {"path", "sigma"}:
            raise ValueError(f"{name} needs path and sigma")
        path = row["path"]
        if not isinstance(path, str) or path not in readings or _number(row["sigma"]) <= 0:
            raise ValueError(f"{name} needs a reading path and positive sigma")
        j = list(readings).index(path)
        indices.append(j)
        units[name] = readings[path]
        sigma.append(row["sigma"])
        calibration = row.get("calibration", {})
        if not isinstance(calibration, dict):
            raise ValueError(f"{name} needs named calibration sources")
        for key, effect in calibration.items():
            if (not isinstance(key, str) or not key.strip() or not isinstance(effect, dict)
                    or set(effect) != {"gain", "offset", "pivot"}):
                raise ValueError("each named calibration source needs gain, offset and pivot")
            gain, offset, pivot = (_number(effect[k]) for k in ("gain", "offset", "pivot"))
            if key not in shared:
                shared[key] = np.zeros((len(draws), len(names)))
            shared[key][:, i] = offset + gain*(draws[:, j]-pivot)

    # For each calibration source, average conditional outer products over
    # physical draws. A gain can matter even when the signal mean is zero.
    root = np.sqrt(probabilities)
    shift = probabilities @ (draws-draws[0])
    mean = draws[0]+shift
    centered = root[:, None]*((draws-draws[0])-shift)
    y = centered[:, list(readings).index(target)]
    X = centered[:, indices]
    effects = {k: root[:, None]*shared[k] for k in sorted(shared)}
    stack = np.vstack([X, np.diag(sigma), *effects.values()])
    rhs = np.pad(y, (0, len(stack)-len(y)))
    results = []
    for subset in combinations(range(len(names)), count):
        selected = [names[i] for i in subset]
        a = stack[:, subset]
        scale = np.linalg.norm(a, axis=0)
        beta, _, rank, _ = np.linalg.lstsq(a/scale, rhs, rcond=None)
        if rank < count:
            raise ValueError(f"unresolved sensor combination {selected}, check noise scales")
        weights = beta/scale
        results.append(dict(channels=selected, weights=weights.tolist(),
                            rms=float(np.linalg.norm(a @ weights-rhs)),
                            physical_rms=float(np.linalg.norm(X[:, subset] @ weights-y)),
                            noise_rms=float(np.linalg.norm(np.asarray(sigma)[list(subset)]*weights)),
                            calibration_rms={k: float(np.linalg.norm(v[:, subset] @ weights))
                                             for k, v in effects.items()}))
    results.sort(key=lambda row: row["rms"])
    result = dict(target=target, unit=readings[target], mean=float(mean[list(readings).index(target)]),
                prior_std=float(np.linalg.norm(y)), channel_units=units,
                centers=dict(zip(names, mean[indices].tolist())), ranked=results)
    if "observed" in spec:
        result["conditioning"] = _condition(spec["observed"], names, draws[:, indices],
                                             sigma, shared, probabilities)
    return result


def _condition(observed, names, predictions, sigma, shared, prior):
    """Integrate Gaussian calibration sources separately for every physical draw."""
    if not isinstance(observed, dict) or set(observed)-set(names):
        raise ValueError("give observed values by channel, null or absent for missing")
    ids = [i for i, name in enumerate(names) if observed.get(name) is not None]
    data = np.asarray([_number(observed[names[i]]) for i in ids])
    noise = np.asarray(sigma)[ids]
    scores = []
    distances = []
    for j, prediction in enumerate(predictions):
        # Whiten independent noise first so kelvin and radians can share a fit.
        residual = (data-prediction[ids])/noise
        covariance = np.eye(len(ids))
        for effect in shared.values():
            scaled = effect[j, ids]/noise
            covariance += np.outer(scaled, scaled)
        factor = np.linalg.cholesky(covariance)
        z = np.linalg.solve(factor, residual)
        distances.append(float(z @ z))
        scores.append(-.5*distances[-1]-np.log(np.diag(factor)).sum())
    if not np.isfinite(scores).all():
        raise ValueError("check observation and noise scales")
    weights = np.exp(scores-np.max(scores))*prior
    weights /= weights.sum()
    return dict(used=[names[i] for i in ids], missing=[s for s in names if observed.get(s) is None],
                squared_mahalanobis=distances, probabilities=weights.tolist(),
                effective_count=float(1/(weights @ weights)))
