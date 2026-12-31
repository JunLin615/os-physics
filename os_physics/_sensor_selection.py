"""Minimum RMS affine prediction from a subset of calibrated observations."""
from itertools import combinations

import numpy as np
from scipy.special import log_ndtr, logsumexp, ndtri_exp, roots_legendre

from .ensemble import _number


def select(spec, readings, draws, probabilities, *, labels=None):
    optional = {"observed", "detection", "persistent", "rounds", "correlation"}
    if not isinstance(spec, dict) or set(spec)-optional != {"target", "channels", "count"}:
        raise ValueError("selection needs target, channels and count")
    target, channels, count = spec["target"], spec["channels"], spec["count"]
    if not isinstance(target, str) or target not in readings:
        raise ValueError("select a target reading path")
    if not isinstance(channels, dict) or type(count) is not int or not 1 <= count <= len(channels):
        raise ValueError("count must select one or more available channels")
    if not all(isinstance(k, str) and k.strip() for k in channels):
        raise ValueError("use named channels")

    names, indices, sigma, shared, units = _channels(channels, readings, draws)

    if "rounds" in spec and ("observed" in spec or "persistent" in spec):
        raise ValueError("use rounds and correlation separately from observed and persistent")
    if "correlation" in spec and "rounds" not in spec:
        raise ValueError("correlation requires rounds")
    if "persistent" in spec:
        keys = spec["persistent"]
        if ("detection" not in spec or "observed" not in spec or not isinstance(keys, list)
                or not keys or not all(isinstance(k, str) and k in shared for k in keys)
                or len(set(keys)) != len(keys)):
            raise ValueError("persistent needs distinct calibration sources, observed and detection")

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
    if "rounds" in spec:
        result["conditioning"] = _rounds(spec, names, readings, draws, probabilities, labels=labels)
    if "observed" in spec:
        result["conditioning"] = _condition(spec["observed"], names, draws[:, indices],
                                             sigma, shared, probabilities)
    return result


def _channels(channels, readings, draws):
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

    return names, indices, sigma, shared, units


def _rounds(spec, names, readings, baseline, prior, future=None, *, labels=None):
    """One physical draw across clocks. Each calibration follows its own stationary AR(1)."""
    rows = spec["rounds"]
    if (not isinstance(rows, list) or not rows or
            any(not isinstance(r, dict) or set(r)-set(names) for r in rows)):
        raise ValueError("rounds needs a nonempty list of channel observations")
    _, indices, sigma, shared, _ = _channels(spec["channels"], readings, baseline)
    lag = spec.get("correlation", {})
    if not isinstance(lag, dict) or set(lag)-set(shared) or any(abs(_number(r)) > 1 for r in lag.values()):
        raise ValueError("correlation needs calibration keys with one-step values in [-1,1]")
    observed = {(i, k): v for i, row in enumerate(rows) for k, v in row.items()}
    predictions = [baseline[:, indices]]*len(rows)
    blocks = [shared]*len(rows)
    given = 0
    if future is not None:
        given = sum(isinstance(v, dict) for v in observed.values())
        observed.update({(len(rows), k): v for k, v in spec["detection"].items()})
        predictions.append(future[:, indices])
        blocks.append(_channels(spec["channels"], readings, future)[3])
    effects = {}
    for key in shared:
        rho = lag.get(key, 0.)
        # The initial error has unit variance. Each later innovation
        # contributes (1-rho**2) before propagation to subsequent rounds.
        for j in range(len(blocks)):
            scale = np.sqrt(1-rho**2) if j else 1.
            if scale:
                effects[key, j] = np.hstack([block[key]*(scale*rho**(i-j)) if i >= j
                                             else np.zeros_like(block[key])
                                             for i, block in enumerate(blocks)])
    channels = [(i, k) for i in range(len(blocks)) for k in names]
    result = _condition(observed, channels, np.hstack(predictions), sigma*len(blocks),
                        effects, prior, given=given, labels=labels)
    if prior is not None:
        result.update(round_count=len(rows), correlation=lag)
        for key in ("used", "missing"):
            result[key] = [list(item) for item in result[key]]
        detail = result.get("censored", {})
        for event in detail.get("events", [detail]):
            if "channel" in event:
                event["channel"] = list(event["channel"])
    return result


def detection(spec, readings, draws, prior, posterior, baseline):
    """Probability of all gates passing on the next exposure."""
    gates = spec["detection"]
    if not isinstance(gates, dict) or not gates or not all(isinstance(x, dict) for x in gates.values()):
        raise ValueError("provide detection thresholds by channel")
    names, indices, sigma, shared, _ = _channels(spec["channels"], readings, draws)
    report = _condition(gates, names, draws[:, indices], sigma, shared, None)["censored"]
    success = np.exp(report["log_probability"])
    report["success"] = float(prior @ success)
    if "persistent" in spec:
        # Old and new measurements have distinct independent read errors.
        # Reuse only the named latent factors, with design-specific gains.
        _, _, _, old, _ = _channels(spec["channels"], readings, baseline)
        effects = {}
        for key, v in old.items():
            if key in spec["persistent"]:
                effects[key] = np.hstack([v, shared[key]])
            else:
                effects[(key, 0)] = np.hstack([v, np.zeros_like(v)])
                effects[(key, 1)] = np.hstack([np.zeros_like(v), shared[key]])
        observed = {(0, k): v for k, v in spec["observed"].items()}
        given = sum(isinstance(v, dict) for v in observed.values())
        observed.update({(1, k): v for k, v in gates.items()})
        both = [(j, name) for j in (0, 1) for name in names]
        predictions = np.hstack([baseline[:, indices], draws[:, indices]])
        conditional = _condition(observed, both, predictions, sigma*2, effects, None,
                                 given=given)["censored"]
        report.update(persistent=list(spec["persistent"]),
                      conditional_log_probability=conditional["log_probability"])
        if "log_change" in conditional:
            report["conditional_log_change"] = conditional["log_change"]
        success = np.exp(conditional["log_probability"])
    if "rounds" in spec:
        conditional = _rounds(spec, names, readings, baseline, None, draws)["censored"]
        report["conditional_log_probability"] = conditional["log_probability"]
        if "log_change" in conditional:
            report["conditional_log_change"] = conditional["log_change"]
        success = np.exp(conditional["log_probability"])
    if posterior is not None:
        report["conditional_success"] = float(np.asarray(posterior["probabilities"]) @ success)
    return report


def _quadrature(count):
    """Two integration budgets for the Gaussian orthant integral on a unit cube."""
    if count <= 1:
        return []
    if count == 2:
        # Cluster nodes at both tails of the truncated inverse normal.
        rules = []
        for n in (64, 128):
            x, w = roots_legendre(n)
            t = (x+1)*np.pi/2
            rules.append((np.log(np.sin(t/2)**2)[:, None], np.log(w*np.pi/4*np.sin(t))))
        return rules
    from scipy.stats import qmc
    points = qmc.Sobol(count-1, scramble=True, seed=76).random_base2(14)
    return [(np.log(points[:n]), -np.log(n)) for n in (4096, 16384)]


def _joint_tail(bounds, factor, rules, given):
    """Genz conditional transformation, retaining small probabilities in log space."""
    if not np.any(np.tril(factor, -1)):
        return float(log_ndtr(bounds[given:]/np.diag(factor)[given:]).sum()), 0.

    # Integrate the least probable marginal first to avoid concentrating
    # its mass at an endpoint of an earlier inverse CDF.
    score = bounds/np.linalg.norm(factor, axis=1)
    order = np.r_[np.argsort(score[:given], kind="stable"),
                  given+np.argsort(score[given:], kind="stable")]
    bounds = bounds[order]
    factor = np.linalg.cholesky(factor[order] @ factor[order].T)
    estimates = []
    for log_u, log_w in rules:
        z = np.empty_like(log_u)
        total = np.zeros(len(z))
        for i, bound in enumerate(bounds):
            if i == given:
                # Integrate previously reported events on the same nodes as
                # the joint event, so the ratio stays bounded by one.
                denominator = logsumexp(total+log_w) if given else 0.
            log_p = log_ndtr((bound-z[:, :i] @ factor[i, :i])/factor[i, i])
            total += log_p
            if i < z.shape[1]:
                z[:, i] = ndtri_exp(log_p+log_u[:, i])
        estimates.append(float(logsumexp(total+log_w)-denominator))
    return min(0., estimates[-1]), abs(estimates[1]-estimates[0])


def _condition(observed, names, predictions, sigma, shared, prior, *, given=0, labels=None):
    """Integrate Gaussian calibration sources separately for every physical draw."""
    if not isinstance(observed, dict) or set(observed)-set(names):
        raise ValueError("give observed values by channel, null or absent for missing")
    ids = [i for i, name in enumerate(names) if observed.get(name) is not None]
    numeric = [i for i in ids if not isinstance(observed[names[i]], dict)]
    censored = [i for i in ids if i not in numeric]
    ids = numeric+censored
    k = len(numeric)
    data = [observed[names[i]] for i in numeric]
    signs = np.ones(len(ids))
    events, tails, changes = [], [], []
    for j, i in enumerate(censored, k):
        event = observed[names[i]]
        if set(event) not in ({"below"}, {"above"}):
            raise ValueError("use below or above per censored channel")
        direction, threshold = next(iter(event.items()))
        signs[j] = 1 if direction == "below" else -1
        data.append(threshold)
        events.append(dict(channel=names[i], direction=direction, threshold=threshold))
    evidence = {}
    if events:
        detail = events[0] if len(events) == 1 else dict(events=events, log_change=changes)
        evidence["censored"] = dict(**detail, log_probability=tails)
    rules = _quadrature(len(events))
    data = np.asarray([_number(x) for x in data])
    # Sign reversal makes every event an upper bound. Reverse both the
    # residual and its calibration covariance with all other channels.
    scale = signs/np.asarray(sigma)[ids]
    scores, distances = [], []
    for j, prediction in enumerate(predictions):
        residual = (data-prediction[ids])*scale
        covariance = np.eye(len(ids))
        for effect in shared.values():
            scaled = effect[j, ids]*scale
            covariance += np.outer(scaled, scaled)
        factor = np.linalg.cholesky(covariance)
        z = np.linalg.solve(factor[:k, :k], residual[:k])
        log_event = 0.
        if events:
            bounds = residual[k:]-factor[k:, :k] @ z
            log_event, change = _joint_tail(bounds, factor[k:, k:], rules, given)
            tails.append(log_event)
            changes.append(change)
        distances.append(float(z @ z))
        scores.append(-.5*distances[-1]-np.log(np.diag(factor)[:k]).sum()+log_event)
    if not np.isfinite(scores).all():
        raise ValueError("check observation and noise scales")
    if prior is None:
        return evidence
    if labels is not None:
        scores = scores+labels
        if not np.any(np.isfinite(scores)):
            raise ValueError("incompatible joint detection evidence")
        evidence["joint_signals"] = True
        # Common Gaussian normalization cancels across trigger hypotheses.
        evidence["log_joint_kernel"] = float(logsumexp(scores+np.log(prior)))
    weights = np.exp(scores-np.max(scores))*prior
    weights /= weights.sum()
    return dict(used=[names[i] for i in sorted(ids)], **evidence, missing=[s for s in names if observed.get(s) is None],
                squared_mahalanobis=distances, probabilities=weights.tolist(),
                effective_count=float(1/(weights @ weights)))


def exposure_example(job):
    """Synthetic bright core with a weak satellite crossing the near edge."""
    from copy import deepcopy
    design = job["inputs"]["design"]
    sensor = design["steps"][1]["case"]
    sensor.update(spot=dict(offsets_m=[[0, 0], [.007000087, 0]], power_W=[.001, 1e-8],
                            near=dict(responsivity_A_W=1), far=dict(responsivity_A_W=1)),
                  exposures=[dict(near_s=[1, 3], far_s=[1, 3])])
    alternate = deepcopy(design)
    alternate["steps"][1]["case"]["spot"]["offsets_m"][1][0] -= 2e-7
    case = job["steps"][0]["case"]
    gate = "steps/detector/fields/exposures/0/"
    lost, angle = gate+"near/missed_J", gate+"reading_rad/0"
    case["readings"].update({lost: "J", angle: "rad"})
    case["selection"]["channels"]["leak"] = dict(path=lost, sigma=2e-9)
    case["selection"].update(target=angle, observed=dict(leak=dict(above=15e-9), cold=None))
    case["comparison"] = dict(model=alternate, criteria={angle: dict(target=0, limit=4e-6, tie=0)})
    return job


def detection_example(job):
    """A shared electrometer zero affects both plane comparators."""
    case = job["steps"][0]["case"]
    spec = case["selection"]
    threshold = .002000005
    for plane in ("near", "far"):
        path = f"steps/detector/fields/exposures/0/{plane}/charge_C"
        case["readings"][path] = "C"
        spec["channels"][plane] = dict(
            path=path, sigma=3e-9, calibration=dict(zero=dict(offset=2e-9, gain=0., pivot=0.)))
    spec.update(observed=dict(near=dict(above=threshold), far=dict(below=threshold)),
                detection=dict(near=dict(above=threshold), far=dict(above=threshold)))
    return job
