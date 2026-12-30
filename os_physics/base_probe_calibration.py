"""Reading envelopes for box-constrained nonnegative patch response tables."""
from fractions import Fraction

import numpy as np


def extrema(readings, low, high):
    """Min and max of a weighted average, ignoring all-zero choices."""
    rows = sorted((Fraction(float(x)), Fraction(a), Fraction(b))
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

    return [float(min(averages_for(rows))), float(max(averages_for(reversed(rows))))]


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
