"""Refit the same pair of exponential probe paths in both experiments."""
import argparse
from fractions import Fraction as F
import json

from os_physics.panel_partition import _range
from .panel_clock_envelope import study as clock
from .panel_common_calibration import rebuild
from .panel_joint_readout import _mixed_table, calibration_slopes, spread_cost
from .panel_single_grid import fit_samples, models


def average(a, b, fast_weight=.5):
    if not 0 <= fast_weight <= 1:
        raise ValueError("expected a fast path fraction in [0, 1]")
    w = F(fast_weight)
    return [w*F(x)+(1-w)*F(y) for x, y in zip(a, b, strict=True)]


def parallel(record, spread_s, both, fast_weight=.5):
    """Preserve a shared half spacing through calibration and the timed pulse."""
    if not 0 <= spread_s < float("inf"):
        raise ValueError("expected finite nonnegative lag half spacing")
    if not 0 <= fast_weight <= 1:
        raise ValueError("expected a fast path fraction in [0, 1]")
    w = F(fast_weight)
    # Choose a common spacing 2d and center the *weighted* delay at tau.
    fast, slow = (1-w)*2*F(spread_s), w*2*F(spread_s)
    for fit in record["fits"]:
        if not (fit["lag_s"]-float(fast) > record["pulse"]["lag_drift_s"]
                and fit["lag_s"]+float(slow)+record["pulse"]["lag_drift_s"] < float("inf")):
            raise ValueError("both paths need positive lag across the drift range")

    def path(offset):
        fits = [dict(fit, lag_s=fit["lag_s"]+offset) for fit in record["fits"]]
        return models(dict(record, fits=fits), both)

    grid, short = path(-float(fast))
    long = path(float(slow))[1] if spread_s else short
    rows = []
    for a, b in zip(short, long, strict=True):
        i = a["hypothesis"]
        lag = record["fits"][i]["lag_s"]
        table = {k: average(v, b["table"][k], w) for k, v in a["table"].items()}
        terms = [average(x, y, w) for x, y in zip(a["terms"], b["terms"], strict=True)]
        rows.append(dict(hypothesis=i, method=a["method"], table=table, terms=terms,
                         calibration_lags_s=[lag-float(fast), lag+float(slow)],
                         pulse_lags_s=[a["timing"]["lag_s"], b["timing"]["lag_s"]],
                         jump_s=a["timing"]["jump_s"], cutoff_s=a["timing"]["cutoff_s"]))
    return grid, rows


def study(record, spread_s=.001, both=False, fast_weight=.5):
    if "pulse" not in record:
        return dict(unresolved="missing calibrated pulse")
    times = record["pulse"]["times_s"]
    triple = [.02, .06, .1]
    if sorted(set(times)) != times or not set(triple) <= set(times):
        raise ValueError("need distinct ordered samples including 20, 60 and 100 ms")
    try:
        grid, rows = parallel(record, spread_s, both, fast_weight)
        return dict(grid=grid, spread_s=spread_s, fast_weight=fast_weight,
                    models=[{k: v for k, v in row.items() if k not in ("table", "terms")}
                            for row in rows],
                    triple=fit_samples(record, rows, triple),
                    full=fit_samples(record, rows, times))
    except ArithmeticError as exc:
        return dict(unresolved=str(exc), spread_s=spread_s, fast_weight=fast_weight)


def shared(records, spread_s=.001, both=False, fast_weight=.5):
    """Require one calibration and one pulse witness across multiple grids."""
    if len(records) < 2:
        raise ValueError("compare at least two grids")
    if any("pulse" not in r for r in records):
        return dict(unresolved="missing calibrated pulse")
    first = records[0]
    times = first["pulse"]["times_s"]
    if sorted(set(times)) != times:
        raise ValueError("expected ordered distinct pulse times")
    for r in records[1:]:
        if any(r[k] != first[k] for k in (
                "observations_K", "allowance_K", "timestamp_s", "clock_s", "jitter_s")):
            raise ValueError("different calibration observations or clocks")
        if any(r["pulse"][k] != first["pulse"][k] for k in (
                "times_s", "models", "jump_s", "off_s", "jitter_s", "lag_drift_s",
                "cap", "relative", "allowance_K")):
            raise ValueError("different pulse schedules or gains")
        if any(a[k] != b[k] for a, b in zip(r["fits"], first["fits"], strict=True)
               for k in ("wire_J_K", "depth_contrast", "lag_s")):
            raise ValueError("different probe or contact hypotheses")
    grids, rows, individual = [], [], []
    result = dict(spread_s=spread_s, fast_weight=fast_weight, grids=grids, individual=individual)
    for i, r in enumerate(records):
        try:
            grid, block = parallel(r, spread_s, both, fast_weight)
            if grid in grids:
                raise ValueError("duplicate grid")
            grids.append(grid)
            rows.extend(dict(row, grid_index=i) for row in block)
            individual.append(fit_samples(r, block, times))
        except ArithmeticError as exc:
            return dict(result, unresolved=str(exc), failed_index=i)
    result["models"] = [{k: v for k, v in row.items() if k not in ("table", "terms")}
                        for row in rows]
    try:
        result["joint"] = fit_samples(first, rows, times)
    except ArithmeticError as exc:
        result["joint"] = dict(unresolved=str(exc))
    return result


def envelope(record, max_spread_s=9.8e-6):
    """Enclose every equal-weight pair from a single lag to the given spacing."""
    if "pulse" not in record:
        return dict(unresolved="missing calibrated pulse")
    p = record["pulse"]
    shortest = min(F(fit["lag_s"])-F(p["lag_drift_s"]) for fit in record["fits"])
    if not 0 <= max_spread_s < shortest:
        raise ValueError("need positive lags throughout the spacing range")
    base = clock(record, lag_cells=4, jump_cells=16)
    if "remaining_K" not in base:
        return base
    d = F(max_spread_s)
    costs = []
    try:
        for fit in record["fits"]:
            center = rebuild(fit)
            edge = _mixed_table(fit, max_spread_s)
            change = max(abs(F(a)-b) for k in center
                         for a, b in zip(center[k], edge[k], strict=True))
            slope = max(calibration_slopes(fit["depth_contrast"]).values())
            # Chord remainder of the symmetric mean as a function of d.
            error = F(9, 64)*slope*d*d/(F(fit["lag_s"])-d)
            costs.append((change, error))
    except ArithmeticError as exc:
        return dict(unresolved=str(exc), single=base)
    mass = sum(F(w) for _, _, _, w in base["nominal"]["pulse_support"])
    calibration = (1-2*mass)*max(x+y for x, y in costs)
    # Whole unfiltered pulse slope is bounded by max(gain) * power / capacity.
    pulse = 2*mass*(1+F(p["relative"]))*F(2000, 41)*spread_cost(shortest, 0, d)
    remaining = F(base["remaining_K"][0])-calibration-pulse
    return dict(single=base, maximum_spread_s=max_spread_s,
                columns=[dict(endpoint_change_K=_range([x]), chord_K=_range([y])) for x, y in costs],
                calibration_cost_K=_range([calibration]), pulse_cost_K=_range([pulse]),
                remaining_K=_range([remaining]), conditionally_separated=remaining > 0)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files", nargs="+")
    p.add_argument("--both", action="store_true", help="one witness across both inverse contours")
    p.add_argument("--shared", action="store_true", help="fit all input grids simultaneously")
    p.add_argument("--fast-weight", type=float, nargs="+",
                   help="fast fractions to test at fixed mean delay and path spacing")
    group = p.add_mutually_exclusive_group()
    group.add_argument("--spread-s", type=float, nargs="+")
    group.add_argument("--envelope-s", type=float, help="bound all half spacings up to this limit")
    args = p.parse_args()
    if args.envelope_s is not None and (args.both or args.fast_weight or args.shared):
        p.error("the continuous envelope requires separate grids, equal weights and the primary inverse")
    records = []
    for path in args.files:
        with open(path, encoding="utf8") as source:
            record = json.load(source)
        if args.shared:
            records.append(record)
        elif args.envelope_s is not None:
            print(json.dumps(envelope(record, args.envelope_s), allow_nan=False), flush=True)
        else:
            for d in args.spread_s or [.001]:
                for w in args.fast_weight or [.5]:
                    print(json.dumps(study(record, d, args.both, w), allow_nan=False), flush=True)
    if args.shared:
        for d in args.spread_s or [.001]:
            for w in args.fast_weight or [.5]:
                print(json.dumps(shared(records, d, args.both, w), allow_nan=False), flush=True)
