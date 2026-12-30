"""Exclude common pulse readings for a continuum of probe weights and spacings."""
import argparse
from fractions import Fraction as F
import json

from os_physics.panel_partition import _range
from .panel_clock_envelope import study as clock
from .panel_common_calibration import rebuild
from .panel_joint_readout import calibration_slopes


def delay(lag_s, half_spacing_s):
    """Equivalent delay in s for any mean-preserving two-path mixture."""
    lag, d = map(F, (lag_s, half_spacing_s))
    if d < 0 or lag <= 2*d:
        raise ValueError("need positive lag throughout the weight and spacing box")
    # E|h| = 4w(1-w)d, E h² = 4w(1-w)d². The linear term cancels.
    return min(d, F(9, 16)*d*d/(lag-2*d))


def column_cost(fit, half_spacing_s, cells):
    """Interpolate both lags, retaining zero first moment of their offsets."""
    if type(cells) is not int or cells < 1:
        raise ValueError("need positive subdivision count per side")
    t, d = F(fit["lag_s"]), F(half_spacing_s)
    direct = delay(t, d)
    slope = max(calibration_slopes(fit["depth_contrast"]).values())
    step = 2*d/cells
    knots = {j: t+j*step for j in range(-cells, cells+1)}
    rounding = max(abs(x-F(float(x))) for x in knots.values())
    tables = {j: rebuild(dict(fit, lag_s=float(x))) for j, x in knots.items()}
    # Each interpolated pair is a probability on knots with mean t.
    # Every supported negative/positive pair has index distance <= cells+2.
    peak = F(0)
    for i in range(1, cells+1):
        for j in range(1, min(cells, cells+2-i)+1):
            for key, nominal in tables[0].items():
                for a, b, y in zip(tables[-i][key], tables[j][key], nominal, strict=True):
                    peak = max(peak, abs((j*F(a)+i*F(b))/(i+j)-F(y)))
    remainder = slope*(rounding+F(9, 64)*step**2/(t-2*d))
    return dict(peak=peak, remainder=remainder, direct=slope*direct,
                cost=min(slope*direct, peak+remainder))


def study(record, max_spread_s=9.8e-6, cells=4):
    if "pulse" not in record:
        return dict(unresolved="missing calibrated pulse")
    p = record["pulse"]
    smallest = min(F(fit["lag_s"]) for fit in record["fits"])-F(p["lag_drift_s"])
    pulse = (1+F(p["relative"]))*F(2000, 41)*delay(smallest, max_spread_s)
    base = clock(record, lag_cells=4, jump_cells=16)
    if "remaining_K" not in base:
        return base
    try:
        columns = [column_cost(fit, max_spread_s, cells) for fit in record["fits"]]
    except ArithmeticError as exc:
        return dict(unresolved=str(exc), single=base)
    mass = 2*sum(F(w) for _, _, _, w in base["nominal"]["pulse_support"])
    calibration = (1-mass)*max(row["cost"] for row in columns)
    remaining = F(base["remaining_K"][0])-calibration-mass*pulse
    return dict(single=base, maximum_spread_s=max_spread_s, cells=cells,
                columns_K=[{k: _range([v]) for k, v in row.items()} for row in columns],
                calibration_cost_K=_range([calibration]), pulse_cost_K=_range([mass*pulse]),
                remaining_K=_range([remaining]), conditionally_separated=remaining > 0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="+")
    parser.add_argument("--max-spread-s", type=float, default=9.8e-6)
    parser.add_argument("--cells", type=int, default=4)
    args = parser.parse_args()
    for path in args.files:
        with open(path, encoding="utf8") as source:
            r = study(json.load(source), args.max_spread_s, args.cells)
            print(json.dumps(r, allow_nan=False), flush=True)
