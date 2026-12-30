"""Find indispensable follow-up samples for a fixed outer separation test."""
from fractions import Fraction as F

from os_physics.panel_partition import _range
from .panel_many import dot, optimize


def indispensable(calibration, predictions, times, allowance):
    """Delete all constraints at a time together, retaining one common fit."""
    times = tuple(times)
    if (not times or len(set(times)) != len(times) or not predictions
            or len(predictions) % len(times) or not 0 <= allowance < float("inf")):
        raise ValueError("need distinct times, complete row groups and a split radius")
    radius = F(allowance)

    def check(keep):
        rows = list(calibration)
        rows.extend(row for i, row in enumerate(predictions) if i % len(times) in keep)
        result = optimize(rows, 128)
        if result is None:
            return dict(unresolved="no verified split optimum")
        return dict(minimum_outer_radius=_range([result[-1]]), separated=result[-1] > radius)

    all_ids = set(range(len(times)))
    full = check(all_ids)
    if not full.get("separated"):
        return dict(full=full, unresolved="full schedule lacks verified separation")
    drops, required = [], set()
    for i, t in enumerate(times):
        outcome = check(all_ids-{i})
        drops.append(dict(omitted_s=t, **outcome))
        if outcome.get("separated") is False:
            required.add(i)
    # No subset of an overlapping outer model can regain separation
    # by dropping more constraints. If the required set alone separates,
    # it is the unique smallest separating subset of this schedule.
    reduced = check(required)
    result = dict(full=full, deletions=drops, required_s=[times[i] for i in sorted(required)],
                  reduced=reduced, minimum_count_lower=len(required))
    if reduced.get("separated"):
        result.update(minimum_count=len(required), unique_minimum_count=len(required))
    elif reduced.get("separated") is False:
        # All separating supersets need at least one more sample.
        additions = [dict(added_s=times[i], **check(required | {i}))
                     for i in sorted(all_ids-required)]
        result.update(minimum_count_lower=len(required)+1, additions=additions)
        if any(r.get("separated") for r in additions):
            result["minimum_count"] = len(required)+1
            if (all("separated" in r for r in additions)
                    and sum(r["separated"] for r in additions) == 1):
                result["unique_minimum_count"] = len(required)+1
        else:
            result["unresolved"] = "no verified separation with one additional sample"
    else:
        result["unresolved"] = "unverified minimum on required samples"
    return result


def holdout_margin(fixed, prediction_rows, times, holdout_s):
    """Minimize extra symmetric K radius only on withheld pulse samples.

    The last variable is unused in both inputs. Each prediction row already
    includes both models' complete outer allowances in its RHS. Keep every
    other sample fixed while varying one common set of nuisance parameters.
    """
    times, withheld = tuple(times), tuple(holdout_s)
    if (not withheld or len(set(withheld)) != len(withheld)
            or len(set(times)) != len(times) or not set(withheld) <= set(times)
            or not prediction_rows or len(prediction_rows) % len(times)):
        raise ValueError("need distinct schedule and holdout times and complete row groups")
    if any(v[-1] for rows in (fixed, prediction_rows) for v, _ in rows):
        raise ValueError("reserve the last variable for the holdout radius")
    training, test = list(fixed), []
    for i, (v, rhs) in enumerate(prediction_rows):
        if times[i % len(times)] in withheld:
            test.append((v[:-1]+[-2], rhs))
        else:
            training.append((v, rhs))
    result = dict(holdout_s=list(withheld), retained_s=[t for t in times if t not in withheld])
    fit = optimize(training+test, 128)
    if fit is None:
        # Distinguish failure to recover a basis from incompatibility
        # already forced by the retained timing groups alone. Drop every
        # withheld constraint before minimizing the retained radius.
        retained = [(v[:-1]+[-2], rhs) for v, rhs in training[len(fixed):]]
        trial = optimize(list(fixed)+retained, 128) if retained else None
        if trial is not None:
            result.update(retained_extra_radius_K=_range([trial[-1]]),
                          retained_separated=trial[-1] > 0)
            if trial[-1] > 0:
                return dict(result, unresolved="retained samples already exclude a common fit")
        return dict(result, unresolved="no verified holdout optimum")
    return dict(result, extra_radius_K=_range([fit[-1]]), exact_extra_radius_K=str(fit[-1]),
                conditionally_separated=fit[-1] > 0)


def observed_holdout(fixed, prediction_rows, times, models, radii, observations_K):
    """Minimum extra K radius needed for specified held-out temperature changes."""
    times = tuple(times)
    if (not observations_K or not set(observations_K) <= set(times)
            or len(set(times)) != len(times) or not prediction_rows
            or len(prediction_rows) % len(times) or not models
            or any(not abs(x) < float("inf") for x in observations_K.values())):
        raise ValueError("need finite observations at distinct pulse times and complete rows")
    training = list(fixed)
    training.extend(row for i, row in enumerate(prediction_rows)
                    if times[i % len(times)] not in observations_K)
    if any(v[-1] for v, _ in training):
        raise ValueError("reserve the last variable for the holdout radius")
    groups = []
    for grids, errors in zip(models, radii, strict=True):
        if not grids or len(errors) != len(times):
            raise ValueError("need grids and one radius per time")
        rows = []
        for grid in grids:
            for t, v, radius in zip(times, grid, errors, strict=True):
                if t not in observations_K:
                    continue
                if v[-1] or not 0 <= radius < float("inf"):
                    raise ValueError("need unused final coefficient and nonnegative finite radius")
                for sign in (-1, 1):
                    rows.append(([sign*x for x in v[:-1]]+[-1],
                                 F(radius)+sign*F(observations_K[t])))
        groups.append(rows)

    def evaluate(rows):
        fit = optimize(training+rows, 128)
        if fit is None:
            return dict(unresolved="retained set infeasible or no verified optimum")
        return dict(extra_radius_K=_range([fit[-1]]), excluded=fit[-1] > 0)

    return dict(observed_change_K=[dict(time_s=t, value_K=x) for t, x in observations_K.items()],
                by_hypothesis=[evaluate(rows) for rows in groups],
                together=evaluate([row for group in groups for row in group]))


def energy_boundary(fixed, predictions, lines, times, omit=()):
    """Least sqrt(J) satisfying all pairwise affine error envelopes."""
    from itertools import permutations, product

    if (not times or not set(omit) <= set(times) or len(set(times)) != len(times)
            or len(predictions) < 2 or any(v[-1] for v, _ in fixed)):
        raise ValueError("need distinct times, matching omitted samples and a free objective")
    rows = list(fixed)
    rows.append(([0]*(len(predictions[0][0])-1)+[-1], 0))
    groups = list(zip(predictions, lines, strict=True))
    sources = []
    for i, j in permutations(range(len(groups)), 2):
        a, left = groups[i]
        b, right = groups[j]
        for t, x, y, u, v in zip(times, a, b, left, right, strict=True):
            if t in omit:
                continue
            if x[-1] or y[-1] or not u or not v:
                raise ValueError("need unused objective and nonempty envelopes")
            delta = [p-q for p, q in zip(x[:-1], y[:-1], strict=True)]
            # min(u1,u2) + min(v1,v2) = min over all four sums.
            for (c, m), (d, n) in product(u, v):
                if min(m, n) < 0:
                    raise ValueError("energy slopes must be nonnegative")
                rows.append((delta+[-m-n], c+d))
                sources.append((t, i, j, bool(m), bool(n)))

    def active(solution, constraints):
        return [dict(time_s=t, left=i, right=j, left_energy=a, right_energy=b)
                for (t, i, j, a, b), (v, rhs) in constraints if dot(v, solution) == rhs]

    def support(dual, constraints, start, objective):
        # Raising a single reading allowance by d raises every
        # pairwise RHS at that time by 2d. Keep the same feasible
        # dual to get a global lower support for the new optimum.
        weights = {}
        for i, weight in dual.items():
            if i >= start:
                t = constraints[i-start][0][0]
                weights[t] = weights.get(t, F(0))+2*weight
        return dict(objective=objective, by_time=[
            dict(time_s=t, penalty_per_K=_range([w])) for t, w in sorted(weights.items())])

    constraints = list(zip(sources, rows[len(fixed)+1:], strict=True))
    fit = optimize(rows, 128, with_dual=True)
    if fit is None:
        # At arbitrarily large energy only zero-slope rows remain.
        # Test those separately with one extra K radius per reading.
        plateau = [(source, (v[:-1]+[-2], rhs))
                   for source, (v, rhs) in constraints if not v[-1]]
        trial = optimize(list(fixed)+[row for _, row in plateau], 128, with_dual=True) if plateau else None
        if trial is not None and trial[0][-1] > 0:
            trial, dual = trial
            return dict(unresolved="no finite energy can restore outer overlap",
                        support=support(dual, plateau, len(fixed), "extra_radius_K"),
                        plateau_separated=True, plateau_extra_radius_K=_range([trial[-1]]),
                        active=active(trial, plateau))
        return dict(unresolved="no verified energy optimum")
    fit, dual = fit
    return dict(minimum_J=_range([fit[-1]**2]), exact_J=str(fit[-1]**2),
                root_J_half=_range([fit[-1]]),
                support=support(dual, constraints, len(fixed)+1, "sqrt_J"),
                active=active(fit, constraints))
