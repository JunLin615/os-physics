"""Compare full filtered A−B aperture changes on Q3 and analytic Ritz spaces."""
from fractions import Fraction
from functools import partial
import json

import numpy as np

from .base_probe_cubic import aperture, shift
from .base_probe_ritz import product
from .base_probe_ritz_integrals import analytic, patch
from .base_probe_signed_path import peak, trace
from .base_probe_signed_space import point


def mean(p, axis, vertex, width):
    if not width:
        return point(p, vertex, axis)
    factors = [np.full(2*p, 2.)]
    for c in vertex:
        if not 0 < width <= 2*min(c, 100-c):
            raise ValueError("square must lie on the end face")
        center, radius = Fraction(c)/50-1, Fraction(width)/100
        factors.append(patch(p, center-radius, center+radius))
    return np.kron(axis, product(*factors)).astype(float)


def ritz(p, data, probe):
    forms = tuple(np.asarray(a, float) for a in analytic(p)[:3])
    yield from aperture(data, forms, partial(mean, p, probe["axis"]))


def study():
    times = np.arange(161)/4000
    signals, rows = {}, {}
    for name, k, assembly in (("Q3_1", 1, partial(shift, order=3)),
                              ("Q3_2", 2, partial(shift, order=3)),
                              ("Ritz3", 3, ritz), ("Ritz4", 4, ritz)):
        signal, report = trace(k, times, assembly=assembly)
        signals[name] = signal
        rows[name] = dict(report, values_m=signal.tolist(), peak=peak(times, signal))
    comparisons = {}
    for a, b in (("Q3_2", "Q3_1"), ("Ritz4", "Ritz3"), ("Q3_2", "Ritz4")):
        comparisons[f"{a}_minus_{b}"] = peak(times, signals[a]-signals[b])
    return dict(times_s=times.tolist(), square_minus_point=rows, difference_peaks=comparisons)


if __name__ == "__main__":
    print(json.dumps(study(), allow_nan=False))
