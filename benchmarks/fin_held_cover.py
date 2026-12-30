"""Relax all refresh phases and bounded consecutive losses to physical time bands."""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from .fin_causal import records
from .fin_memory import checked_clock, clock_box, cover
from .fin_reference import study


def projection(period_us, max_missed, spacing_us, jitter_us, scale_high, rate):
    """Displacement from the nominal label clock after centring the near hold age."""
    if (any(type(v) is not int or v < 0 for v in
            [period_us, max_missed, spacing_us, jitter_us]) or not period_us
            or not 0 <= rate < scale_high):
        raise ValueError("check positive period, nonnegative timing budgets and clock rates")
    half = F(period_us*(max_missed+1), 2000000)
    spacing, jitter = F(spacing_us, 10**6), F(jitter_us, 10**6)
    high, r = F(str(scale_high)), F(str(rate))

    def allowance(index):
        # At retained tick t + index*spacing + jitter - age, price the
        # affine shift relative to t+spacing-half. Price the residual's
        # change from its checked value at t using the full displacement.
        farthest = max(index*spacing, abs(index*spacing-2*half))+jitter
        return high*(half+jitter+(index-1)*spacing)+r*farthest

    return spacing-half, allowance(1), allowance(2)


def compare(runs, checks, period_us, max_missed, spacing_us, jitter_us, loss, cells, apertures=None):
    if not isinstance(checks, dict) or checks.get("held") is not None:
        raise ValueError("provide independent timing checks without conditioned temperatures")
    settings = dict(cells=cells, k_range=(12,18), lag_s=2., mismatch_s=.1, skew_s=.01,
                    near_K=0., loss=loss, far_outliers=2, missing_near=True, averaged_slew=True,
                    slew=1., kernel_skew=True, recent=True, spike_area=True, centred=True,
                    local_loss=True, dual=True, layer_tents=True, lag_area=True)
    near_bound = isinstance(apertures,dict) and "minimum_near_K" in apertures
    if apertures is not None and not near_bound:
        from .fin_apertures import allowance
        spatial = allowance(apertures, settings["k_range"][0], loss[1])
        settings["far_K"] = 1.05*spatial["near_units_K"]
    options, scale, audit = checked_clock(checks, runs, settings)
    origin, near, far = projection(period_us, max_missed, spacing_us, jitter_us,
                                   F(audit["scale"][1]), checks["rate"])
    options["near_K"] += float(near)*settings["slew"]
    options["skew_s"] += float(far)
    options, drift = clock_box(options, scale, 1e-6)
    if near_bound:
        from .fin_apertures import from_near
        spatial = from_near(apertures,runs,options,1e-5*scale[1])
        options["spatial_mismatch"] = spatial
    result = cover(runs, **options)
    result.update(clock_checks=audit, nominal_origin_s=str(origin),
                  period_us=period_us, max_missed=max_missed, spacing_us=spacing_us,
                  jitter_us=jitter_us, far_drift_K_s=drift, far_drift_at_physical_sample=True)
    if apertures is not None:
        result.update(apertures=apertures, spatial_allowance=spatial)
    result["reference"] = study(result, rate=1e-5*scale[1], difference_K=.004)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("first", type=Path)
    p.add_argument("second", type=Path)
    p.add_argument("clock_checks", type=Path)
    p.add_argument("--period-us", type=int, required=True)
    p.add_argument("--max-missed", type=int, required=True)
    p.add_argument("--spacing-us", type=int, default=100)
    p.add_argument("--jitter-us", type=int, default=0)
    p.add_argument("--loss", type=float, nargs=2, default=[.9,1])
    p.add_argument("--cells", type=int, default=32)
    p.add_argument("--apertures", type=Path)
    args = vars(p.parse_args())
    if args["apertures"] is not None:
        args["apertures"] = json.loads(args["apertures"].read_text())
    runs = records(args.pop("first"), args.pop("second"))
    marks = json.loads(args.pop("clock_checks").read_text())
    print(json.dumps(compare(runs, marks, **args), allow_nan=False))
