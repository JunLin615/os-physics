"""Finite-library prediction sets for two thermometers with shared offsets."""
import numpy as np
from scipy.stats import chi2


def predict(training_K, library_K, future_difference_K, sigma_K, *,
            reference_K=None, reference_sigma_K=None, coverage=.95):
    """Invert a joint Gaussian test, keeping disconnected prediction intervals.

    Training has shape (times, 2) or (runs, times, 2). Library shape is
    (candidates, times, 2), with one future auxiliary-minus-primary mean
    per candidate. Optional reference readings measure the additive offset
    independently at each training time. All noise samples are independent
    before contrasts. Bounds predict one new measured difference per run.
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
    residual = y[:, None] - models
    scale = np.sqrt(2.)*sigma_K
    score = np.sum(((residual[..., 1]-residual[..., 0])/scale)**2, axis=-1)
    dof = y.shape[1]+1
    if reference_K is not None:
        ref = np.atleast_2d(np.asarray(reference_K, float))
        if (ref.shape != y.shape[:2] or not np.isfinite(ref).all()
                or not 0 < reference_sigma_K < np.inf):
            raise ValueError("one finite offset per pair and positive reference noise required")
        width = np.hypot(reference_sigma_K, sigma_K/np.sqrt(2.))
        score += np.sum(((residual.mean(axis=-1)-ref[:, None])/width)**2, axis=-1)
        dof += y.shape[1]
    cutoff = chi2.ppf(coverage, dof)
    half = scale*np.sqrt(np.maximum(cutoff-score, 0.))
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
