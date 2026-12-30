"""Reading envelopes for box-constrained nonnegative patch response tables."""
from fractions import Fraction

import numpy as np


def _extrema(readings, low, high):
    """Min and max of a weighted average, ignoring all-zero choices."""
    rows = sorted((Fraction(x), Fraction(a), Fraction(b))
                  for x, a, b in zip(readings, low, high, strict=True))

    def averages_for(direction):
        total = sum(a for _, a, _ in rows)
        value = sum(x*a for x, a, _ in rows)
        averages = [value/total] if total else []
        for x, a, b in direction:
            total += b-a
            value += x*(b-a)
            if total:
                averages.append(value/total)
        return averages

    return min(averages_for(rows)), max(averages_for(reversed(rows)))


def extrema(readings, low, high):
    return [float(x) for x in _extrema(readings, low, high)]


def sensitivity_range(table, basis, phi, axis, means, initial):
    """Retained modes, with fixed timing, lag and initial indication."""
    fractions = [Fraction(point["fraction"]) for point in basis]
    if min(fractions) <= 0:
        raise ArithmeticError("response grid exceeds floating point")
    lower, upper = [[mass*Fraction(x) for mass, x in zip(
        fractions, np.asarray(table[field], float).ravel(), strict=True)] for field in ("lower", "upper")]
    readings = []
    for point in basis:
        shape = phi.reshape(-1, 3, means.shape[1])[point["vertices"]]
        projection = np.einsum("i,j,ijk->k", point["weights"], axis, shape)
        value = means @ projection+initial
        if not np.isfinite(value).all():
            raise ArithmeticError("nonfinite profile knot reading")
        point["predicted_m"] = value.tolist()
        readings.append(value)
    return [extrema(row, lower, upper) for row in np.asarray(readings).T]


def common_response(table, basis, readings_m, slide_m=None):
    """Fit one bounded response table to all log gates, with a support lower bound."""
    from scipy.optimize import linprog
    from scipy.sparse import bmat, csr_matrix, eye

    shape = np.shape(table["values"])
    low, high = [np.asarray(table[field], float).ravel() for field in ("lower", "upper")]
    masses = [Fraction(item["fraction"]) for item in basis]
    lower = [m*Fraction(x) for m, x in zip(masses, low, strict=True)]
    upper = [m*Fraction(x) for m, x in zip(masses, high, strict=True)]
    total = sum(upper)
    ratios = np.array([float(m/total) for m in upper])
    floor = np.divide(low, high, out=np.zeros_like(low), where=high > 0)
    responses = np.array([item["predicted_m"] for item in basis]).T
    errors = responses-np.asarray(readings_m)[:, None]
    if not np.isfinite(errors).all():
        raise ArithmeticError("nonfinite calibration error")
    scale = abs(errors).max() or 1.
    if slide_m is not None:
        if not np.isfinite(slide_m).all():
            raise ArithmeticError("nonfinite translation reading")
        scale = max(abs(errors).max(), np.max(np.abs(slide_m))) or 1.
    matrix = errors/scale*ratios
    gates, knots = matrix.shape
    # q is the knot sensitivity relative to its upper bound, scaled
    # by t so ratios @ q = 1. The last variable bounds all residuals.
    basis_id = eye(knots, format="csr")
    slack = csr_matrix(-np.ones((gates, 1)))
    A = bmat([[csr_matrix(matrix), None, slack],
              [csr_matrix(-matrix), None, slack],
              [basis_id, csr_matrix(-np.ones((knots, 1))), None],
              [-basis_id, csr_matrix(floor[:, None]), None]], format="csr")
    objective = np.r_[np.zeros(knots+1), 1.]
    equality = np.r_[ratios, 0., 0.]
    bounds = [(0., None)]*len(objective)
    if slide_m is not None:
        from scipy.sparse import hstack

        # A translation within a single linear face adds the same
        # displacement increment to every normalized sensitivity basis.
        change = np.asarray(slide_m)/scale
        column = np.r_[change, -change, np.zeros(2*knots)]
        A = hstack([A, csr_matrix(column[:, None])])
        bounds.append((0., 1.))
        objective = np.r_[objective, 0.]
        equality = np.r_[equality, 0.]
    result = linprog(objective, A, np.zeros(A.shape[0]),
                     equality[None], [1.], bounds=bounds, method="highs")
    # Re-evaluate in physical coordinates. Even a poor optimizer result
    # cannot establish feasibility without an admissible table.
    values = np.asarray(table["values"], float).ravel()
    dual = np.zeros(gates)
    fraction = 0.
    if result.success and result.x[knots] > 0:
        if slide_m is not None:
            fraction = float(np.clip(result.x[-1], 0., 1.))
        proposed = np.clip(result.x[:knots]/result.x[knots], floor, 1.)*high
        proposed = np.clip(proposed, low, high)
        if np.any(proposed > 0):
            values = proposed
        first, second = np.split(result.ineqlin.marginals[:2*gates], 2)
        dual = second-first
        dual /= np.linalg.norm(dual, 1) or 1.
    weights = [m*Fraction(x) for m, x in zip(masses, values, strict=True)]
    denominator = sum(weights)
    prediction = [sum(w*Fraction(x) for w, x in zip(weights, row, strict=True))/denominator
                  for row in responses]
    if slide_m is not None:
        prediction = [x+Fraction(fraction)*Fraction(d)
                      for x, d in zip(prediction, slide_m, strict=True)]
    observed = list(map(Fraction, readings_m))
    maximum = max(abs(x-y) for x, y in zip(prediction, observed, strict=True))
    signed = list(map(Fraction, dual))
    divisor = sum(map(abs, signed)) or 1
    support = [sum(d*(Fraction(x)-y) for d, x, y in zip(signed, row, observed, strict=True))/divisor
               for row in responses.T]
    shift = 0
    if slide_m is not None:
        shift = min(0, sum(d*Fraction(x) for d, x in zip(signed, slide_m, strict=True))/divisor)
    minimum = max(0, _extrema(support, lower, upper)[0]+shift)
    if minimum > maximum:
        raise ArithmeticError("inconsistent response bracket")
    return dict(lp_success=bool(result.success), values=values.reshape(shape).tolist(),
                predicted_m=list(map(float, prediction)), minimum_peak_m=[float(minimum), float(maximum)],
                support=dual.tolist(), **({} if slide_m is None else dict(slide_fraction=fraction)))


def _mode_pair(point):
    tail = point["truncation"]
    high = np.asarray(tail["bound_m"])
    low = -high
    for key in ("", "lag_", "decay_", "envelope_", "coherent_"):
        if key+"correction_m" in tail:
            offset = np.asarray(tail[key+"correction_m"])
            radius = np.asarray(tail[key+"remainder_m"])
            low = np.maximum(low, offset-radius)
            high = np.minimum(high, offset+radius)
    if np.any(low > high):
        return None
    values = np.array(point["predicted_m"])
    return values+low, values+high


def mode_intervals(table, basis, readings_m=None):
    """Enclose complete-basis extrema and a shared calibration from knot tail bounds."""
    masses = [Fraction(point["fraction"]) for point in basis]
    lower, upper = [[m*Fraction(x) for m, x in zip(
        masses, np.asarray(table[field], float).ravel(), strict=True)] for field in ("lower", "upper")]
    centers = []
    for point in basis:
        pair = _mode_pair(point)
        if pair is None:
            return dict(status="inconsistent tail bounds")
        low, high = pair
        point["all_modes_m"] = np.stack(pair, axis=-1).tolist()
        centers.append(dict(point, predicted_m=.5*low+.5*high))
    intervals = np.array([point["all_modes_m"] for point in basis]).transpose(1, 0, 2)
    ranges = [[extrema(lo, lower, upper)[0], extrema(hi, lower, upper)[1]]
              for lo, hi in intervals.transpose(0, 2, 1)]
    result = dict(status="bounded", range_m=ranges)
    if readings_m is None:
        return result
    result["fit"] = _interval_fit(table, centers, readings_m, intervals, masses, lower, upper)
    return result


def _interval_fit(table, centers, readings_m, intervals, masses, lower, upper, motion=None):
    # Fit interval centers for a trial table and a signed support only.
    # Recheck both against the full knot intervals, including endpoint signs.
    center = None if motion is None else .5*motion[:, 0]+.5*motion[:, 1]
    seed = common_response(table, centers, readings_m, center)
    weights = [m*Fraction(x) for m, x in zip(
        masses, np.ravel(seed["values"]), strict=True)]
    total = sum(weights)
    predictions = [[sum(w*Fraction(x) for w, x in zip(weights, side, strict=True))/total
                    for side in pair] for pair in intervals.transpose(0, 2, 1)]
    if motion is not None:
        fraction = Fraction(seed["slide_fraction"])
        predictions = [[value+fraction*Fraction(dx) for value, dx in zip(pair, delta, strict=True)]
                       for pair, delta in zip(predictions, motion, strict=True)]
    observations = list(map(Fraction, readings_m))
    maximum = max(abs(value-y) for pair, y in zip(predictions, observations, strict=True)
                  for value in pair)
    signed = list(map(Fraction, seed["support"]))
    divisor = sum(map(abs, signed)) or 1
    support = [sum(d*(Fraction(x[int(d < 0)])-y)
                   for d, x, y in zip(signed, row, observations, strict=True))/divisor
               for row in intervals.transpose(1, 0, 2)]
    shift = 0
    if motion is not None:
        shift = min(0, sum(d*Fraction(x[int(d < 0)])
                           for d, x in zip(signed, motion, strict=True))/divisor)
    minimum = max(0, _extrema(support, lower, upper)[0]+shift)
    if minimum > maximum:
        raise ArithmeticError("inconsistent response interval bracket")
    return dict(values=seed["values"], support=seed["support"],
                center_lp_success=seed["lp_success"],
                **({} if motion is None else dict(slide_fraction=seed["slide_fraction"])),
                predicted_intervals_m=np.asarray(predictions, float).tolist(),
                minimum_peak_m=[float(minimum), float(maximum)])


def delayed_response(table, basis, readings_m, delays, curvature, slide=None):
    """One table and one delay. Each basis point carries a knot by gate array."""
    observed = np.asarray(readings_m)
    samples = np.stack([p["predicted_m"] for p in basis], axis=1)
    masses = [Fraction(p["fraction"]) for p in basis]
    lower, upper = [[m*Fraction(x) for m, x in zip(
        masses, np.asarray(table[field], float).ravel(), strict=True)] for field in ("lower", "upper")]
    changes = [None]*len(delays) if slide is None else slide["predicted_m"]
    motion = None if slide is None else np.stack((changes, changes), axis=-1)
    fits = [common_response(table, [dict(p, predicted_m=values)
                                    for p, values in zip(basis, row, strict=True)], readings_m, change)
            for row, change in zip(samples, changes, strict=True)]
    return _delay_cells(delays, curvature, fits, samples, samples, observed, lower, upper, motion)


def delayed_modes(table, basis, readings_m, delays, curvature, slide=None):
    """Fit a witness at each delay using interval-valued mode sums."""
    pairs = [_mode_pair(p) for p in basis]
    if any(pair is None for pair in pairs):
        return dict(status="inconsistent tail bounds")
    low, high = np.asarray(pairs).transpose(1, 2, 0, 3)
    masses = [Fraction(p["fraction"]) for p in basis]
    lower, upper = [[m*Fraction(x) for m, x in zip(
        masses, np.asarray(table[field], float).ravel(), strict=True)] for field in ("lower", "upper")]
    fits = []
    motion = None
    if slide is not None:
        pair = _mode_pair(slide)
        if pair is None:
            return dict(status="inconsistent tail bounds")
        motion = np.stack(pair, axis=-1)
    for i, (lo, hi) in enumerate(zip(low, high, strict=True)):
        # The LP proposes a witness and a support. Recheck against
        # both interval endpoints before trusting either.
        centers = [dict(fraction=p["fraction"], predicted_m=row)
                   for p, row in zip(basis, .5*lo+.5*hi, strict=True)]
        intervals = np.stack((lo.T, hi.T), axis=-1)
        fits.append(_interval_fit(table, centers, readings_m, intervals, masses, lower, upper,
                                  None if motion is None else motion[i]))
    return dict(status="bounded", **_delay_cells(
        delays, curvature, fits, low, high, np.asarray(readings_m), lower, upper, motion))


def _delay_cells(delays, curvature, fits, low, high, observed, lower, upper, motion):
    limits = [fit["minimum_peak_m"][1]
              for fit in fits]
    index = int(np.argmin(limits))
    limit = limits[index]
    margins = np.diff(delays)[:, None, None]**2*curvature/8
    if not np.isfinite(margins).all():
        raise ArithmeticError("nonfinite delay chord allowance")
    floors = []
    for i, margin in enumerate(margins):
        floor = 0.
        # Both supports hold throughout this delay cell. At either end
        # minimize over tables, allowing different tables for the lower bound.
        for fit in fits[i:i+2]:
            d = np.asarray(fit["support"])
            d = d/(np.linalg.norm(d, 1) or 1.)
            endpoints = np.where(d < 0, high[i:i+2], low[i:i+2])
            projected = (endpoints-observed) @ d-margin @ abs(d)
            if motion is not None:
                # At a fixed table each gate changes affinely in position.
                # Both endpoint supports hold throughout the delay cell.
                step = np.where(d < 0, motion[i:i+2, :, 1], motion[i:i+2, :, 0])
                projected += np.minimum(0., step @ d)[:, None]
            floor = max(floor, min(extrema(row, lower, upper)[0] for row in projected))
        floors.append(floor)
    if min(floors) > limit:
        raise ArithmeticError("inconsistent delay fit bracket")
    return dict(minimum_peak_m=[min(floors), limit], delay_s=float(delays[index]),
                witness=fits[index], interval_lower_m=floors, max_chord_m=float(margins.max()))
