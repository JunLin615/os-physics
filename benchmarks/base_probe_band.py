"""Clock-offset and sensor-lag rectangles for the synthetic one-tetrahedron pulse."""
import argparse
import json

import numpy as np

from os_physics.project import run
from os_physics.sensor_log import acceleration_drive
from .base_probe_clock import log_panels, refine
from .base_probes import request


def lag_rates(windows, times, acceleration):
    """Supremum of lag sensitivity in m/s for the benchmark's axial displacement."""
    # The free vertex sees -2.5 times axial acceleration, weighted by
    # 0.4 at the probe. The other two modes have zero z projection.
    # Bound velocity by impulse and displacement by impulse / omega.
    rates = []
    for start, stop in windows:
        grid = np.r_[times[times < stop], stop]
        values = np.abs(np.interp(grid, times, acceleration))
        impulse = np.diff(grid) @ (values[:-1]+values[1:])/2
        rates.append(impulse*min(1., 2/(np.sqrt(12000.)*(stop-start))))
    return np.asarray(rates)


def study(lag_s, bins, offsets_s, gain, tolerances_m, depth, guard_m):
    if (not 0 < lag_s[0] < lag_s[1] < np.inf or type(bins) is not int or bins < 1
            or not 0 < gain[0] <= gain[1] < np.inf or not all(0 <= x < np.inf for x in tolerances_m)
            or not 0 <= guard_m < np.inf or type(depth) is not int or not 0 <= depth <= 20):
        raise ValueError("check lag, bin count, positive gain, tolerances, guard and depth")
    case = request()
    probe = case["relative_probes"]["side"]
    windows = np.array(probe["windows_s"])
    coverage, panels = log_panels(windows, probe.pop("log"), offsets_s)
    drive = acceleration_drive(case["times_s"], case["acceleration_logs"], 3)
    rates = lag_rates(windows, np.array(drive["times_s"]), np.array(drive["support_m_s2"])[:, 2])
    rows = []
    cuts = np.linspace(*lag_s, bins+1)
    for a, b in zip(cuts, cuts[1:]):
        tau = (a+b)/2
        probe["readout"] = dict(tau_s=tau, initial_m=0.)
        response = run(case, "base_history")["relative_probes"]["side"]
        point, = response["candidates"]
        nominal = point["predicted_m"]
        allowance = rates*max(tau-a, b-tau)*gain[1]
        cells = [cell for panel in panels for cell in refine(
            *panel, nominal, gain, tolerances_m, depth, guard_m+allowance)]
        rows.append(dict(lag_s=[a, b], nominal_m=nominal, lag_allowance_m=allowance.tolist(),
                         cells=cells))
    return dict(offsets_s=offsets_s, covered_offsets_s=coverage, gain=gain, lag_s=lag_s,
                tolerances_m=tolerances_m, lag_rate_bounds_m_s=rates.tolist(),
                depth=depth, guard_m=guard_m, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lag-s", type=float, nargs=2, default=[.001, .010])
    parser.add_argument("--bins", type=int, default=128)
    parser.add_argument("--offsets-s", type=float, nargs=2, default=[-.001, .003])
    parser.add_argument("--gain", type=float, nargs=2, default=[.95, 1.05])
    parser.add_argument("--tolerances-m", type=float, nargs=2, default=[.5e-6, 3e-6])
    parser.add_argument("--guard-m", type=float, default=1e-14)
    parser.add_argument("--depth", type=int, default=7)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
