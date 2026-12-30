"""Full lagged A−B under opposite drives, with physical end-face footprints."""
from functools import partial
import json

import numpy as np
from scipy.linalg import eigh

from .base_hex import _axis_mean, assemble
from .base_probe_ritz import product
from .base_probe_signed_path import peak, trace
from .base_probe_witness import CASES


def weights(n, center_mm, width_mm):
    """One Q2 line measurement on [0, 100] mm. Zero width selects a point."""
    a, b = center_mm-width_mm/2, center_mm+width_mm/2
    if not 0 <= a <= b <= 100 or width_mm < 0:
        raise ValueError("the entire footprint must lie on the end face")
    if width_mm:
        if a == b:
            raise ValueError("footprint collapsed in floating point")
        return _axis_mean(np.linspace(0., 100., n+1), a, b)
    x = center_mm*n/100
    i = min(n-1, int(x))
    t = x-i
    row = np.zeros(2*n+1)
    row[2*i:2*i+3] = [(1-t)*(1-2*t), 4*t*(1-t), t*(2*t-1)]
    return row


def tip(n, axis, vertex, width_mm):
    x = np.zeros(4*n)
    x[-1] = 1.
    return np.kron(axis, product(x, *(weights(n, c, width_mm) for c in vertex)))


def brick(n, data, probe, *, width_mm):
    mass, stiffness, loads, _, _, order = assemble(n, return_permutation=True)
    square, modes = eigh(stiffness.toarray(), mass.toarray())
    if square[0] <= 0:
        raise ArithmeticError("nonpositive brick eigenvalue")
    _, a, _, gains, _ = CASES["A"]
    _, b, _, opposite, _ = CASES["B"]
    if not np.array_equal(gains, np.negative(opposite)):
        raise ValueError("opposite drives required")
    row = sum(tip(n, probe["axis"], vertex, width_mm) for vertex in (a, b))
    drive = np.asarray(data["base_m_s2"])*[0., *gains]
    force = -drive @ loads.T @ modes
    decay = data["mass_per_s"]+data["stiffness_s"]*square
    yield square, row @ modes[order], force, decay


def study():
    samples = np.arange(161)/4000
    rows = {}
    signals = {}
    for n in (1, 2):
        for width in (0, 4):
            key = f"n{n}_{width}mm"
            signal, report = trace(n, samples, assembly=partial(brick, width_mm=width))
            signals[key] = signal
            rows[key] = dict(report, peak=peak(samples, signal), values_m=signal.tolist())
    changes = {}
    for a, b in (("n2_0mm", "n1_0mm"), ("n2_4mm", "n1_4mm"),
                 ("n1_4mm", "n1_0mm"), ("n2_4mm", "n2_0mm")):
        changes[f"{a}_minus_{b}"] = peak(samples, signals[a]-signals[b])
    return dict(times_s=samples.tolist(), traces=rows, difference_peaks=changes)


if __name__ == "__main__":
    print(json.dumps(study(), allow_nan=False))
