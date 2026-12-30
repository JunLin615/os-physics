"""Transport a single-grid pulse exclusion across continuous timing intervals."""
import argparse
from fractions import Fraction as F
from itertools import product
import json

from os_physics.panel_partition import _range
from .panel_clock import kernel
from .panel_heater_spill import spill_cost
from .panel_hull import gains
from .panel_many import dot
from .panel_single_grid import fit_samples, models


def knots(lo, hi, n):
    if type(n) is not int or n < 1 or not 0 <= lo < hi < float("inf"):
        raise ValueError("positive count and ordered timing limits required")
    return [lo]+[lo+(hi-lo)*i/n for i in range(1, n)]+[hi]


def transport(record, row, weights, lag_cells, jump_cells, step_K, spill):
    p = record["pulse"]
    i = row["hypothesis"]
    fit = record["fits"][i]
    drift = p["lag_drift_s"]
    lags = knots(fit["lag_s"]-drift, fit["lag_s"]+drift, lag_cells)
    jumps = knots(min(p["jump_s"][i]), max(p["jump_s"][i]), jump_cells)
    stops = knots(p["off_s"]-p["jitter_s"], p["off_s"]+p["jitter_s"], 1)
    if lags[0] <= 0 or jumps[-1] > stops[0]:
        raise ValueError("need positive lag and ordered pulse edges")
    vertices = gains(p["relative"], p["cap"])
    g = 1+F(p["relative"])
    delta = min(2*F(p["relative"]), F(p["cap"]))
    total = sum(map(abs, weights))
    # Compare a single gain pair and one clock schedule across all supported times.
    times = p["times_s"]
    old = [dot(weights, col) for col in zip(*row["terms"])]
    rise = kernel(fit)
    worst = None
    for lag in lags:
        path = dict(fit, lag_s=lag)
        def response(start):
            return sum(w*F(rise(path, t-start)) for w, t in zip(weights, times, strict=True)
                       if w and t > start)
        start = response(0.)
        changed = list(map(response, jumps))
        ended = list(map(response, stops))
        for j, k, (a, b) in product(range(len(jumps)), range(len(stops)), vertices):
            change = a*(start-changed[j]-old[0])+b*(changed[j]-ended[k]-old[1])
            if worst is None or change < worst:
                worst = change
                corner = dict(lag_s=lag, jump_s=jumps[j], cutoff_s=stops[k],
                              gains=list(map(str, (a, b))))

    # Same second derivative bounds as panel_hull.error. Gain magnitudes
    # sum to at most 2g, and only |b-a| multiplies the jump term.
    def square(grid):
        return max(F(b)-F(a) for a, b in zip(grid, grid[1:]))**2
    remainder = total*F(2000, 41)/(8*F(lags[0]))*(
        8*g*square(lags)+delta*square(jumps)+g*square(stops))
    numerical = total*2*g*F(step_K)
    relocation = total*spill_cost(fit["depth_contrast"], stops[-1], g, spill,
                                  9000, 5510, .03, energy_J=1e-8,
                                  windows=((0., .025, .5), (.025, .05, 1.)))
    return worst-remainder-numerical-relocation, dict(
        corner=corner, corner_change_K=_range([worst]), interpolation_K=_range([remainder]),
        step_K=_range([numerical]), spill_K=_range([relocation]),
        lag_s=lags, jump_s=jumps, cutoff_s=stops)


def study(record, lag_cells=2, jump_cells=8, step_K=1.00007503470284e-6,
          calibration_K=9.029294081348021e-11, spill=3e-6, sample_s=5e-8):
    if not (0 <= step_K < float("inf") and 0 <= calibration_K < float("inf")
            and 0 <= spill <= 1 and 0 <= sample_s < float("inf")):
        raise ValueError("check nonnegative errors and spill fraction")
    if "pulse" not in record:
        return dict(unresolved="missing pulse")
    times = record["pulse"]["times_s"]
    if len(times) != len(set(times)):
        raise ValueError("duplicate sample times")
    try:
        grid, rows = models(record, False)
        nominal = fit_samples(record, rows, times)
        if "dual" not in nominal:
            return nominal
        weights = [F(0)]*len(times)
        for t, left, right, w in nominal["pulse_support"]:
            weights[times.index(t)] += (right-left)*F(w)
        pulse_mass = sum(F(w) for _, _, _, w in nominal["pulse_support"])
        calibration = (1-2*pulse_mass)*F(calibration_K)
        remaining = F(nominal["extra_K"][0])-calibration
        controls = []
        for row, sign in zip(rows, (1, -1), strict=True):
            change, report = transport(record, row, [sign*w for w in weights],
                                       lag_cells, jump_cells, step_K, spill)
            remaining += change
            controls.append(report)
        # Each sign group of the three step coefficients sums to at
        # most the maximum gain. Steps have slopes in [0, P/C].
        gain = 1+F(record["pulse"]["relative"])
        cost = 2*pulse_mass*F(2000, 41)*gain*F(sample_s)
        fixed = remaining
        remaining -= cost
        return dict(grid=grid, nominal=nominal, controls=controls,
                    fixed_samples_K=_range([fixed]), sample_cost_K=_range([cost]),
                    sample_s=sample_s, spill=spill, step_K=step_K, calibration_K=calibration_K,
                    calibration_cost_K=_range([calibration]), remaining_K=_range([remaining]),
                    conditionally_separated=remaining > 0)
    except ArithmeticError as exc:
        return dict(unresolved=str(exc))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files", nargs="+")
    p.add_argument("--lag-cells", type=int, default=2)
    p.add_argument("--jump-cells", type=int, default=8)
    p.add_argument("--spill", type=float, default=3e-6)
    p.add_argument("--sample-s", type=float, default=5e-8)
    args = p.parse_args()
    for path in args.files:
        with open(path, encoding="utf8") as stream:
            result = study(json.load(stream), args.lag_cells, args.jump_cells,
                           spill=args.spill, sample_s=args.sample_s)
            print(json.dumps(result, allow_nan=False), flush=True)
