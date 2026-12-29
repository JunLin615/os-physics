"""Joint thermometer holdouts for uncertain relative-zero schedules."""

import numpy as np
from scipy.linalg import solve_triangular
from scipy.stats import chi2


def reset_prediction(training_K, physical_difference_K, covariance_K2, holdout,
                     reset_indices, *, measured_difference_K=None, coverage=.95):
    """Test all prespecified reset locations for one fixed physical trajectory.

    In acquisition order, supply physical auxiliary-minus-primary differences,
    the positive definite Gaussian noise covariance of those differences and
    a boolean holdout mask. Training pairs (runs, training times, primary/aux)
    and optional held differences (runs, holdouts) follow their masked orders.
    Index k denotes a new relative zero starting at sample k (0 = no reset).

    Each branch projects its joint ellipsoid onto *anchored* held readings
    in holdout order. Unanchored coordinates are unbounded and omitted from
    the endpoint arrays, but their within-epoch contrasts still count jointly.
    Use endpoints only for retained runs. Union whole branches across resets
    and physical trajectories, without selecting a preferred training fit.
    """
    mean = np.asarray(physical_difference_K, float)
    if mean.ndim != 1:
        raise ValueError("one trajectory required")
    return _predict(training_K, mean[None], covariance_K2, holdout, reset_indices,
                    measured_difference_K, coverage, single=True)


def trajectory_prediction(training_K, library_K, covariance_K2, holdout,
                          reset_indices, *, measured_difference_K=None, coverage=.95):
    """Cross a finite physical library with possible relative-zero changes.

    Supply candidate auxiliary-minus-primary trajectories (candidates × samples)
    in K. Other inputs match reset_prediction. Each reset branch preserves
    (runs, candidates) as the first two axes of scores, masks and endpoints.
    Top-level retained and covered are unions over both dimensions of the
    model family. Their *_by_candidate masks union only over resets. Never
    switch candidate or reset between coordinates of one held vector.
    """
    library = np.asarray(library_K, float)
    if library.ndim != 2 or not library.size:
        raise ValueError("nonempty candidate by sample difference library required")
    return _predict(training_K, library, covariance_K2, holdout, reset_indices,
                    measured_difference_K, coverage, single=False)


def _predict(training_K, mean, covariance_K2, holdout, reset_indices,
             measured_difference_K, coverage, single, schedules=None):
    y = np.asarray(training_K, float)
    cov = np.asarray(covariance_K2, float)
    mask, resets = np.asarray(holdout), np.asarray(reset_indices)
    count, n = mean.shape
    if (mask.dtype.kind != "b" or mask.shape != (n,) or not mask.any() or mask.all()
            or not np.isfinite(mean).all() or n < 3):
        raise ValueError("need at least three finite differences, with training and holdout")
    if (y.ndim != 3 or not y.size or y.shape[1:] != (n-mask.sum(), 2)
            or not np.isfinite(y).all()):
        raise ValueError("finite training pairs required in mask order")
    if schedules is None and (resets.ndim != 1 or not resets.size or resets.dtype.kind not in "iu"
            or (resets < 0).any() or (resets >= n).any()
            or resets.size != np.unique(resets).size):
        raise ValueError("distinct reset sample indices required")
    if schedules is not None:
        if not isinstance(schedules, list) or not schedules:
            raise ValueError("provide reset schedules as a nonempty list")
        for seq in schedules:
            if (not isinstance(seq, list) or any(type(i) is not int or not 0 < i < n for i in seq)
                    or seq != sorted(set(seq))):
                raise ValueError("each schedule needs strictly increasing interior indices")
        if len(set(map(tuple, schedules))) != len(schedules):
            raise ValueError("duplicate reset schedules")
    if not 0 < coverage < 1:
        raise ValueError("coverage must lie in (0, 1)")
    if (cov.shape != (n, n) or not np.isfinite(cov).all()
            or not np.allclose(cov, cov.T, atol=0., rtol=1e-12)):
        raise ValueError("finite symmetric difference covariance required")
    cov = .5*cov + .5*cov.T
    try:
        np.linalg.cholesky(cov)
    except np.linalg.LinAlgError as e:
        raise ValueError("positive definite difference covariance required") from e

    residual = np.zeros((len(y), count, n))
    residual[..., ~mask] = (y[..., 1]-y[..., 0])[:, None]-mean[:, ~mask]
    observed = measured_difference_K is not None
    if observed:
        measured = np.asarray(measured_difference_K, float)
        if measured.shape != (len(y), mask.sum()) or not np.isfinite(measured).all():
            raise ValueError("finite held differences required in mask order")
        residual[..., mask] = measured[:, None]-mean[:, mask]

    branches = [_branch(residual.reshape(-1, n), mean, cov, mask, k, coverage, observed)
                for k in (resets.tolist() if schedules is None else schedules)]
    result = dict(branches=branches)
    if not single:
        for branch in branches:
            for key in ("score", "retained", "lower_K", "upper_K", "joint_score", "covered"):
                if key in branch:
                    array = branch[key]
                    branch[key] = array.reshape(len(y), count, *array.shape[1:])
    for key in ("retained", "covered") if observed else ("retained",):
        union = np.any([b[key] for b in branches], axis=0)
        if not single:
            result[key+"_by_candidate"] = union
            union = union.any(axis=1)
        result[key] = union
    return result


def _branch(residual, mean, cov, mask, k, coverage, observed):
    # Within each epoch subtract one reference reading, preferring training.
    # A held-only epoch has an arbitrary common shift even after conditioning.
    n = len(mask)
    epoch = np.searchsorted(np.atleast_1d(k), np.arange(n), side="right")
    train, held = np.flatnonzero(~mask), np.flatnonzero(mask)
    ref = np.empty(n, int)
    order = np.concatenate((train, held))
    for group in np.unique(epoch):
        members = epoch == group
        ref[members] = order[members[order]][0]
    indices = np.concatenate((train[ref[train] != train], held[ref[held] != held]))
    basis = np.eye(n)
    contrast = basis[indices] - basis[ref[indices]]
    dof = len(indices)
    cutoff = chi2.ppf(coverage, dof) if dof else 0.
    # Lower triangular ordering makes the leading block training-only.
    root = np.linalg.cholesky(contrast @ cov @ contrast.T)
    split = (~mask[indices]).sum()
    delta = (residual[:, indices]-residual[:, ref[indices]]).T
    fitted = (solve_triangular(root[:split, :split], delta[:split], lower=True)
              if split else delta[:0])
    score = np.sum(fitted**2, axis=0)
    rows = np.flatnonzero(mask[indices] & ~mask[ref[indices]])
    j = indices[rows]
    center = residual[:, ref[j]] + (root[rows, :split] @ fitted).T
    # Runs are flattened with candidate varying fastest.
    center += mean[np.arange(len(residual))[:, None] % len(mean), j]
    width = np.sqrt(np.maximum(0., cutoff-score))[:, None]*np.linalg.norm(
        root[rows, split:], axis=1)
    lower, upper = center-width, center+width
    branch = dict(reset_index=k, anchored=~mask[ref[held]], lower_K=lower, upper_K=upper,
                  score=score, retained=score <= cutoff, cutoff=cutoff, dof=dof)
    if isinstance(k, list):
        branch["reset_schedule"] = branch.pop("reset_index")
    if observed:
        innovation = delta[split:]-root[split:, :split] @ fitted
        white = (solve_triangular(root[split:, split:], innovation, lower=True)
                 if innovation.size else innovation)
        joint = score+np.sum(white**2, axis=0)
        if not np.isfinite(joint).all():
            raise ArithmeticError("nonfinite joint reset score")
        branch.update(joint_score=joint, covered=joint <= cutoff)
    if not all(np.isfinite(x).all() for x in (score, lower, upper)):
        raise ArithmeticError("nonfinite reset projection")
    return branch


def solve(*, training_K, library_K, covariance_K2, holdout, reset_indices=None,
          reset_schedules=None, measured_difference_K=None, coverage=.95):
    """JSON analysis preserving complete joint decisions and unbounded epochs."""
    if (reset_indices is None) == (reset_schedules is None):
        raise ValueError("provide either reset_indices or reset_schedules")
    library = np.asarray(library_K, float)
    if library.ndim != 2 or not library.size:
        raise ValueError("nonempty candidate by sample difference library required")
    result = _predict(training_K, library, covariance_K2, holdout, reset_indices,
                      measured_difference_K, coverage, single=False, schedules=reset_schedules)
    branches = result.pop("branches")
    output = {key: value.tolist() for key, value in result.items()}
    output["branches"] = []
    for branch in branches:
        row = {key: value.tolist() if isinstance(value, (np.ndarray, np.generic)) else value
               for key, value in branch.items()}
        row["bounded_indices"] = np.flatnonzero(holdout)[branch["anchored"]].tolist()
        output["branches"].append(row)
    for key in ("retained", "covered"):
        if key in result:
            output[key+"_pairs"] = np.sum([b[key] for b in branches], axis=(0, 2)).tolist()
    return output


def events(*, times_s, model_times_s, library_K, scenarios, training_K,
           covariance_K2, holdout, measured_difference_K=None, coverage=.95):
    """Evaluate paired physical delays and reset logs on the acquisition clock."""
    t, grid, library = (np.asarray(a, float) for a in (times_s, model_times_s, library_K))
    for axis in (t, grid):
        if (axis.ndim != 1 or len(axis) < 2 or not np.isfinite(axis).all()
                or np.any(np.diff(axis) <= 0)):
            raise ValueError("need increasing finite acquisition and model times")
    if (library.ndim != 2 or not len(library) or library.shape[1] != len(grid)
            or not np.isfinite(library).all() or not isinstance(scenarios, list) or not scenarios):
        raise ValueError("need finite trajectories on model grid and nonempty scenarios")
    rows = []
    for scenario in scenarios:
        if not isinstance(scenario, dict) or set(scenario) != {"delay_s", "resets_s"}:
            raise ValueError("pair each delay_s with resets_s")
        delay = np.asarray(scenario["delay_s"], float)
        if delay.shape not in ((), t.shape):
            raise ValueError("provide one delay_s or one value per acquisition")
        resets = np.asarray(scenario["resets_s"], float)
        if (not np.isfinite(delay).all() or resets.ndim != 1 or not np.isfinite(resets).all()
                or np.any(np.diff(resets) <= 0)):
            raise ValueError("finite delay and increasing reset times required")
        starts = np.unique(np.searchsorted(t, resets))
        schedule = starts[(starts > 0) & (starts < len(t))].tolist()
        with np.errstate(over="ignore"):
            query = t-delay
        if not np.isfinite(query).all() or np.any(query[1:] <= query[:-1]):
            raise ValueError("corrected model times must be finite and strictly increasing")
        row = dict(delay_s=delay.tolist(), resets_s=resets.tolist(), reset_schedule=schedule)
        if delay.ndim:
            row["query_s"] = query.tolist()
        rows.append(row)
        if query[0] < grid[0] or query[-1] > grid[-1]:
            row.update(status="outside_model", prediction=None)
            continue
        sampled = [np.interp(query, grid, v) for v in library]
        result = solve(training_K=training_K, library_K=sampled, covariance_K2=covariance_K2,
                       holdout=holdout, reset_schedules=[schedule],
                       measured_difference_K=measured_difference_K, coverage=coverage)
        row.update(status="ok", sampled_K=np.asarray(sampled).tolist(), prediction=result)
    return dict(times_s=t.tolist(), scenarios=rows)


def noise_coverage(covariance_K2, actual_K2, reset_schedule, *, coverage=.95,
                   tolerance=1e-10, max_terms=2048, bias_K=None):
    """Joint acceptance probability under specified mean and covariance errors.

    A Gaussian covariance mismatch makes the joint contrast score a sum
    of independent weighted chi squares. Expand its distribution into
    positive chi-square terms and retain the unallocated probability.
    """
    from scipy.linalg import eigh

    assumed, actual = [np.asarray(x, float) for x in (covariance_K2, actual_K2)]
    if (assumed.ndim != 2 or not len(assumed) or assumed.shape != actual.shape
            or assumed.shape[0] != assumed.shape[1]):
        raise ValueError("matching square covariance matrices required")
    for matrix in (assumed, actual):
        if not np.isfinite(matrix).all() or not np.allclose(matrix, matrix.T, atol=0, rtol=1e-12):
            raise ValueError("finite symmetric covariance required")
        try:
            np.linalg.cholesky(matrix)
        except np.linalg.LinAlgError as error:
            raise ValueError("positive definite covariance required") from error
    n = len(actual)
    if (not 0 < coverage < 1 or not 0 < tolerance < 1 or type(max_terms) != int
            or max_terms < 1 or not isinstance(reset_schedule, list)
            or any(type(k) != int or not 0 < k < n for k in reset_schedule)
            or sorted(set(reset_schedule)) != reset_schedule):
        raise ValueError("check coverage, tolerance, term count and interior reset indices")

    # Adjacent differences span the same contrast space as epoch anchors.
    contrast = np.delete(np.diff(np.eye(n), axis=0),
                         [k-1 for k in reset_schedule], axis=0)
    bias = np.zeros(n) if bias_K is None else np.asarray(bias_K, float)
    if bias.shape != (n,) or not np.isfinite(bias).all():
        raise ValueError("finite expected minus candidate difference per acquisition required")
    d = len(contrast)
    if not d:
        return dict(status="no_contrasts", weights=[], lower=1., upper=1., terms=0)
    weights, modes = eigh(contrast @ actual @ contrast.T, contrast @ assumed @ contrast.T)
    if not np.isfinite(weights).all() or weights[0] <= 0:
        raise ArithmeticError("unresolved contrast spectrum")
    beta = weights[0]
    ratio = 1-beta/weights
    shift2 = (modes.T @ (contrast @ bias))**2/weights
    mass = np.exp(.5*(np.log(beta/weights)-shift2).sum())
    cutoff = chi2.ppf(coverage, d)/beta
    # Series coefficients of prod_i sqrt((1-r_i)/(1-r_i*z)).
    # Logarithmic differentiation gives a geometric recurrence per mode.
    state = np.zeros(d)
    # Noncentral factors add shift² (1-r) z / (2 (1-r z))
    # to the log generating function. Its derivative has a double pole.
    single, double = np.zeros(d), np.zeros(d)
    strength = shift2*(beta/weights)
    total = lower = 0.
    for k in range(max_terms):
        total += mass
        lower += mass*chi2.cdf(cutoff, d+2*k)
        if 1-total <= tolerance or mass == 0:
            break
        state = ratio*(state+mass)
        single = ratio*single+mass
        double = ratio*double+single
        mass = .5*(state.sum()+strength @ double)/(k+1)
    upper = lower+max(0., 1-total)
    return dict(status="ok" if 1-total <= tolerance else "unresolved",
                weights=weights.tolist(), lower=float(min(1., lower)),
                upper=float(min(1., upper)), terms=k+1)


def event_coverage(*, expected_K, times_s, model_times_s, library_K, scenarios,
                   covariance_K2, holdout, runs, seed, coverage=.95, actual_K2=None):
    """Unconditional Gaussian joint coverage of a finite delay/reset library.

    expected_K includes actual offsets on the acquisition clock. The same
    simulated records test every candidate. actual_K2 overrides generated noise.
    """
    from scipy.stats import binomtest, ncx2

    mu, cov = np.asarray(expected_K, float), np.asarray(covariance_K2, float)
    mask = np.asarray(holdout)
    if (mu.ndim != 1 or not np.isfinite(mu).all() or mu.shape != np.shape(times_s)
            or mask.dtype.kind != "b" or mask.shape != mu.shape or mask.all() or not mask.any()
            or type(runs) is not int or runs < 1 or type(seed) is not int or seed < 0):
        raise ValueError("need acquisition means, mixed boolean mask, positive runs and integer seed")
    # Reuse covariance and trajectory checks even if every delay is unsupported.
    reset_prediction(np.zeros((1, (~mask).sum(), 2)), mu, cov, mask, [0], coverage=coverage)
    actual = cov if actual_K2 is None else np.asarray(actual_K2, float)
    if actual_K2 is not None:
        reset_prediction(np.zeros((1, (~mask).sum(), 2)), mu, actual, mask, [0], coverage=coverage)
    noise = np.random.default_rng(seed).standard_normal((runs, len(mu)))
    # Row zero gives the noiseless joint score, hence noncentrality.
    samples = np.vstack([mu, mu+noise @ np.linalg.cholesky(actual).T])
    train = samples[:, ~mask]
    result = events(times_s=times_s, model_times_s=model_times_s, library_K=library_K,
                    scenarios=scenarios, training_K=np.stack([np.zeros_like(train), train], -1),
                    covariance_K2=cov, holdout=mask, measured_difference_K=samples[:, mask],
                    coverage=coverage)
    counts = np.zeros(runs, int)
    rows = []
    for scenario in result["scenarios"]:
        prediction = scenario.pop("prediction")
        sampled = scenario.pop("sampled_K", None)
        rows.append(scenario)
        if prediction is None:
            continue
        branch, = prediction["branches"]
        d = branch["dof"]
        shift = np.asarray(branch["joint_score"][0])
        if actual_K2 is None:
            rates = ncx2.cdf(branch["cutoff"], d, shift) if d else np.ones_like(shift)
            scenario.update(noncentrality=shift.tolist(), probability=rates.tolist())
        else:
            scenario["marginals"] = [
                noise_coverage(cov, actual, scenario["reset_schedule"], coverage=coverage,
                               bias_K=mu-trajectory) for trajectory in sampled]
        accepted = np.asarray(branch["covered"][1:])
        counts += accepted.sum(axis=1)
        scenario.update(dof=d,
                        accepted=accepted.sum(axis=0).tolist(),
                        bounded_indices=branch["bounded_indices"])
    union = None
    if any(row["status"] == "ok" for row in rows):
        hits = int(np.count_nonzero(counts))
        bounds = binomtest(hits, runs).proportion_ci()
        union = dict(accepted=hits, multiple=int((counts > 1).sum()), probability=hits/runs,
                     interval95=[float(bounds.low), float(bounds.high)])
    return dict(scenarios=rows, supported_union=union, runs=runs, seed=seed)
