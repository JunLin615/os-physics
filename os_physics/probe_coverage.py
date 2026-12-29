"""Finite-library prediction sets for two thermometers with shared offsets."""
import numpy as np
from scipy.stats import chi2


def predict(training_K, library_K, future_difference_K, sigma_K, *,
            reference_K=None, reference_sigma_K=None, coverage=.95,
            training_error_K=0., future_error_K=0.):
    """Invert a joint Gaussian test, keeping disconnected prediction intervals.

    Training has shape (times, 2) or (runs, times, 2). Library shape is
    (candidates, times, 2), with one future auxiliary-minus-primary mean
    per candidate. Optional reference readings measure the additive offset
    independently at each training time. All noise samples are independent
    before contrasts. Bounds predict one new measured difference per run.
    Optional deterministic model error bounds apply per training channel
    (scalar or vector by time) and to the future difference (scalar).
    """
    y = np.asarray(training_K, float)
    if y.ndim == 2:
        y = y[None]
    models = np.asarray(library_K, float)
    means = np.asarray(future_difference_K, float)
    if y.ndim != 3 or y.shape[-1] != 2 or not y.size:
        raise ValueError("nonempty training pairs required")
    if (means.ndim != 1 or not means.size or models.shape != (len(means), *y.shape[1:])
            or not all(np.isfinite(a).all() for a in (means, models, y))):
        raise ValueError("finite matched candidates and readings required")
    if not 0 < coverage < 1 or not 0 < sigma_K < np.inf:
        raise ValueError("coverage in (0,1) and positive finite channel noise required")
    if (reference_K is None) != (reference_sigma_K is None):
        raise ValueError("reference readings and uncertainty must be supplied together")
    error = np.broadcast_to(np.asarray(training_error_K, float), (y.shape[1],))
    if not np.isfinite(error).all() or (error < 0).any() or not 0 <= future_error_K < np.inf:
        raise ValueError("finite nonnegative model error bounds required")
    residual = y[:, None] - models
    scale = np.sqrt(2.)*sigma_K
    contrast = np.abs(residual[..., 1]-residual[..., 0])
    score = np.sum((np.maximum(contrast-2*error, 0.)/scale)**2, axis=-1)
    dof = y.shape[1]+1
    if reference_K is not None:
        ref = np.atleast_2d(np.asarray(reference_K, float))
        if (ref.shape != y.shape[:2] or not np.isfinite(ref).all()
                or not 0 < reference_sigma_K < np.inf):
            raise ValueError("one finite offset per pair and positive reference noise required")
        width = np.hypot(reference_sigma_K, sigma_K/np.sqrt(2.))
        common = np.abs(residual.mean(axis=-1)-ref[:, None])
        score += np.sum((np.maximum(common-error, 0.)/width)**2, axis=-1)
        dof += y.shape[1]
    cutoff = chi2.ppf(coverage, dof)
    half = future_error_K + scale*np.sqrt(np.maximum(cutoff-score, 0.))
    if not np.isfinite(score).all() or not np.isfinite(half).all():
        raise ArithmeticError("prediction scale overflow")
    return dict(score=score, dof=dof, cutoff=cutoff, retained=score <= cutoff,
                lower_K=means-half, upper_K=means+half)


def evaluate(prediction, measured_difference_K):
    """Count empty runs as misses. Apply the retention mask before union."""
    values = np.atleast_1d(np.asarray(measured_difference_K, float))
    mask = prediction["retained"]
    if values.shape != (len(mask),) or not np.isfinite(values).all():
        raise ValueError("one finite holdout difference per run required")
    hits = mask & (prediction["lower_K"] <= values[:, None]) & (
        values[:, None] <= prediction["upper_K"])
    return dict(covered=hits.any(axis=1), empty=~mask.any(axis=1), hits=hits)


def intervals(training_K, library_K, future_difference_K, sigma_K, *, reference_K=None,
              reference_sigma_K=None, coverage=.95, training_error_K=0., future_error_K=0.,
              measured_difference_K=None):
    """Merge touching prediction intervals per run and retain candidate indices."""
    p = predict(training_K, library_K, future_difference_K, sigma_K,
                reference_K=reference_K, reference_sigma_K=reference_sigma_K,
                coverage=coverage, training_error_K=training_error_K,
                future_error_K=future_error_K)
    check = evaluate(p, measured_difference_K) if measured_difference_K is not None else None
    runs = []
    for i, mask in enumerate(p["retained"]):
        components = []
        for j in sorted(np.flatnonzero(mask).tolist(), key=p["lower_K"][i].__getitem__):
            lo, hi = float(p["lower_K"][i, j]), float(p["upper_K"][i, j])
            if not components or lo > components[-1]["upper_K"]:
                components.append(dict(lower_K=lo, upper_K=hi, candidates=[j]))
            else:
                components[-1]["upper_K"] = max(hi, components[-1]["upper_K"])
                components[-1]["candidates"].append(j)
        row = dict(components=components, empty=not components,
                   length_K=sum(c["upper_K"]-c["lower_K"] for c in components))
        if check is not None:
            row.update(covered=bool(check["covered"][i]),
                       hits=np.flatnonzero(check["hits"][i]).tolist())
        runs.append(row)
    return dict(runs=runs, dof=p["dof"], cutoff=float(p["cutoff"]))


def shared_bias(training_K, difference_bounds_K, sigma_K, coverage=.95):
    """Joint consistency of paired readings with one unknown relative zero.

    Supply (runs, times, 2) primary/auxiliary readings and (times, 2)
    lower/upper bounds on the physical auxiliary-minus-primary difference
    for ONE shared parameter cell. Independent Gaussian channel noise has
    common standard deviation sigma_K. An arbitrary common offset per pair
    cancels. The auxiliary channel may have a further constant additive bias.
    Returns one minimizing bias (K) and a lower bound on chi-square per run.
    """
    y = np.asarray(training_K, float)
    bounds = np.asarray(difference_bounds_K, float)
    if (y.ndim != 3 or y.shape[2] != 2 or not len(y) or y.shape[1] < 2
            or bounds.shape != y.shape[1:] or not np.isfinite(y).all()
            or not np.isfinite(bounds).all() or (bounds[:, 0] > bounds[:, 1]).any()):
        raise ValueError("finite paired runs and ordered bounds for at least two times required")
    if not 0 < coverage < 1 or not 0 < sigma_K < np.inf:
        raise ValueError("coverage in (0,1) and positive finite channel noise required")
    score, bias = _fit_zero(y, bounds, sigma_K)
    dof = y.shape[1]-1
    cutoff = chi2.ppf(coverage, dof)
    return dict(score=score, dof=dof, cutoff=cutoff, retained=score <= cutoff, bias_K=bias)


def bias_prediction(training_K, difference_bounds_K, future_bounds_K, sigma_K, coverage=.95):
    """Predict a new paired difference with a constant unknown relative zero.

    One physical parameter cell. Apply retained before reading either endpoint.
    The joint test includes the future pair, so its degrees of freedom are
    the number of training times, one higher than the training-only test.
    """
    fit = shared_bias(training_K, difference_bounds_K, sigma_K, coverage)
    future = np.asarray(future_bounds_K, float)
    if future.shape != (2,) or not np.isfinite(future).all() or future[0] > future[1]:
        raise ValueError("ordered finite future difference bounds required")
    dof = fit["dof"]+1
    cutoff = chi2.ppf(coverage, dof)
    keep = fit["score"] <= cutoff
    lower, upper = _project(np.asarray(training_K, float), np.asarray(difference_bounds_K, float),
                            sigma_K, fit["bias_K"], cutoff)
    lower, upper = lower+future[0], upper+future[1]
    if not np.isfinite(lower).all() or not np.isfinite(upper).all():
        raise ArithmeticError("nonfinite bias prediction")
    return dict(lower_K=lower, upper_K=upper, retained=keep,
                dof=dof, cutoff=cutoff)


def _fit_zero(y, bounds, sigma_K):
    delta = y[..., 1]-y[..., 0]
    lo, hi = delta-bounds[:, 1], delta-bounds[:, 0]
    # Minimize sum of squared distances from b to [lo_i, hi_i].
    # Half its derivative is linear between endpoints. Find its first
    # nonnegative knot and interpolate from the preceding knot.
    knots = np.sort(np.concatenate((lo, hi), axis=1), axis=1)
    left = np.zeros(len(y), dtype=int)
    right = np.full(len(y), knots.shape[1]-1)
    row = np.arange(len(y))

    def slope(index):
        b = knots[row, index, None]
        return (b-np.clip(b, lo, hi)).sum(axis=1)

    while (right-left > 1).any():
        mid = (left+right)//2
        negative = slope(mid) < 0
        left = np.where(negative, mid, left)
        right = np.where(negative, right, mid)
    a, b = slope(left), slope(right)
    fraction = np.divide(-a, b-a, out=np.zeros_like(a), where=b > a)
    bias = knots[row, left]*(1-fraction)+knots[row, right]*fraction
    residual = bias[:, None]-np.clip(bias[:, None], lo, hi)
    score = ((residual/sigma_K)**2).sum(axis=1)/2
    if not np.isfinite(score).all() or not np.isfinite(bias).all():
        raise ArithmeticError("nonfinite shared bias fit")
    return score, bias


def _project(y, bounds, sigma_K, bias, cutoff):
    delta = y[..., 1]-y[..., 0]
    lo, hi = delta-bounds[:, 1], delta-bounds[:, 0]
    radius = np.sqrt(2*cutoff)*sigma_K

    def endpoint(direction):
        # For bias b let r be its signed distances to the training intervals.
        # At the joint boundary the future residual cancels sum(r) by
        # stationarity. Squared norm + squared sum increases away from a fit.
        inside = bias
        outside = hi.max(axis=1)+radius if direction > 0 else lo.min(axis=1)-radius
        for _ in range(60):
            mid = inside*.5+outside*.5
            r = (mid[:, None]-np.clip(mid[:, None], lo, hi))/sigma_K
            valid = (np.sum(r*r, axis=1)+r.sum(axis=1)**2 <= 2*cutoff)
            inside, outside = np.where(valid, mid, inside), np.where(valid, outside, mid)
        residual = inside[:, None]-np.clip(inside[:, None], lo, hi)
        return inside+residual.sum(axis=1)

    lower, upper = endpoint(-1), endpoint(1)
    if not np.isfinite(lower).all() or not np.isfinite(upper).all():
        raise ArithmeticError("nonfinite bias prediction")
    return lower, upper


def epoch_prediction(training_K, difference_bounds_K, epoch, future_bounds_K, future_epoch,
                     sigma_K, *, measured_difference_K=None, coverage=.95):
    """Predict a vector of held-out differences with one relative zero per epoch.

    Each training pair (runs, times, 2) and future difference (runs, holdouts)
    has an integer epoch label. Every requested epoch needs a training pair.
    Physical bounds (times or holdouts, 2) belong to one parameter cell.
    Channel errors are independent Gaussian with common SD sigma_K.
    Use projected endpoints only for retained runs. If supplied, the entire
    measured vector is tested jointly, not against a product of projections.
    """
    y = np.asarray(training_K, float)
    bounds = np.asarray(difference_bounds_K, float)
    future = np.asarray(future_bounds_K, float)
    groups, targets = np.asarray(epoch), np.asarray(future_epoch)
    if y.ndim != 3 or not y.size or y.shape[-1] != 2 or not np.isfinite(y).all():
        raise ValueError("finite nonempty paired runs required")
    for labels, box in ((groups, bounds), (targets, future)):
        if (labels.ndim != 1 or not labels.size or labels.dtype.kind not in "iu"
                or box.shape != (labels.size, 2) or not np.isfinite(box).all()
                or (box[:, 0] > box[:, 1]).any()):
            raise ValueError("integer epoch labels and ordered finite difference bounds required")
    if len(groups) != y.shape[1] or not set(targets).issubset(set(groups)):
        raise ValueError("match training epochs and include every requested epoch")
    if not 0 < coverage < 1 or not 0 < sigma_K < np.inf:
        raise ValueError("coverage in (0,1) and positive finite channel noise required")
    labels = np.unique(groups)
    dof = len(groups)+len(targets)-len(labels)
    cutoff = chi2.ppf(coverage, dof)
    scores, biases = zip(*(_fit_zero(y[:, groups == j], bounds[groups == j], sigma_K)
                           for j in labels))
    score = np.sum(scores, axis=0)
    lower = np.empty((len(y), len(targets)))
    upper = np.empty_like(lower)
    joint = np.zeros(len(y))
    if measured_difference_K is not None:
        measured = np.asarray(measured_difference_K, float)
        if measured.shape != lower.shape or not np.isfinite(measured).all():
            raise ValueError("one finite held-out vector per run required")
        pairs = np.stack((np.zeros_like(measured), measured), axis=-1)
    for j, cost, bias in zip(labels, scores, biases):
        train, test = groups == j, targets == j
        if not test.any():
            joint += cost
            continue
        # Unspecified future values can be chosen to give zero residual.
        # All other epochs consume at least their training score.
        budget = np.maximum(0., cutoff-(score-cost))
        a, b = _project(y[:, train], bounds[train], sigma_K, bias, budget)
        lower[:, test] = a[:, None]+future[test, 0]
        upper[:, test] = b[:, None]+future[test, 1]
        if measured_difference_K is not None:
            data = np.concatenate((y[:, train], pairs[:, test]), axis=1)
            box = np.vstack((bounds[train], future[test]))
            joint += _fit_zero(data, box, sigma_K)[0]
    if not all(np.isfinite(x).all() for x in (lower, upper, score, joint)):
        raise ArithmeticError("nonfinite epoch prediction")
    result = dict(epochs=labels, bias_K=np.column_stack(biases), score=score, dof=dof,
                  cutoff=cutoff, retained=score <= cutoff, lower_K=lower, upper_K=upper)
    if measured_difference_K is not None:
        result.update(joint_score=joint, covered=joint <= cutoff)
    return result
