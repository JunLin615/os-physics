"""Full synthetic A minus B sampled along the same physical time grid."""
import json

import numpy as np

from .base_probe_gate_holdout import request
from .base_probe_ritz_time import reference
from .base_probe_signed_space import spectra
from .base_sync import _propagate


def trace(p, samples_s, *, assembly=spectra):
    """Instantaneous lagged A−B and independent checks at load knots and 20 ms."""
    data = request(False)
    probe = data["relative_probes"]["side"]
    times = data["times_s"]
    tau = probe["readout"]["tau_s"]
    grid = np.asarray(samples_s, float)
    if grid.ndim != 1 or not len(grid) or not np.all((times[0] <= grid) & (grid <= times[-1])):
        raise ValueError("supply a nonempty vector of times covered by the drive")
    checks = sorted(set(times+[.02]))
    nodes = np.r_[grid, checks]
    result = np.zeros(len(nodes))
    expected = np.zeros(len(checks))
    counts = []
    for square, row, force, decay in assembly(p, data, probe):
        counts.append(len(square))
        result += _propagate(square, row, force, times, nodes, decay, tau, False)
        expected += np.array(reference(square, row, force, times, tau, checks, 60,
                                       decay=decay, instantaneous=True), float)
    return result[:len(grid)], dict(counts=counts, checks_s=checks,
                                   expm_minus_residues_pm=((result[len(grid):]-expected)*1e12).tolist())


def peak(samples, values):
    i = np.argmax(abs(values))
    return dict(time_s=float(samples[i]), signed_m=float(values[i]))


def study():
    samples = np.arange(161)/4000
    rows = {}
    traces = {}
    for p in (None, 3, 4):
        name = "P1" if p is None else f"Ritz{p}"
        signal, report = trace(p, samples)
        traces[name] = signal
        rows[name] = dict(report, peak=peak(samples, signal), values_m=signal.tolist())
    differences = {f"Ritz4_minus_{name}": peak(samples, traces["Ritz4"]-traces[name])
                   for name in ("P1", "Ritz3")}
    return dict(times_s=samples.tolist(), traces=rows, difference_peaks=differences)


if __name__ == "__main__":
    print(json.dumps(study(), allow_nan=False))
