"""Find indispensable follow-up samples for a fixed outer separation test."""
from fractions import Fraction as F

from os_physics.panel_partition import _range
from .panel_many import optimize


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
        return dict(result, unresolved="retained set infeasible or no verified holdout optimum")
    return dict(result, extra_radius_K=_range([fit[-1]]), exact_extra_radius_K=str(fit[-1]),
                conditionally_separated=fit[-1] > 0)
