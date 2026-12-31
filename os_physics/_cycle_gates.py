"""Compare finite exposures on a common cycle clock."""
import math

from .ray_monitor import _expose


def _sign_run(difference, previous, floor):
    if difference is None or abs(difference) <= floor:
        return 0
    sign = 1 if difference > 0 else -1
    return previous + sign if previous * sign > 0 else sign


def evaluate(samples, reference, baseline, width, repetition, missing, *,
             windows_s, consecutive, limit_rad, limit_K, drift_floor_rad,
             max_far_loss_J, limit_m=None):
    """Track consecutive closure of temperature and optical observations."""
    rows = repetition["rows"]
    period = samples[width]["time_s"] - samples[0]["time_s"]
    paths = ((samples[n*width:n*width+width+1], reference, row)
             for n, row in enumerate(rows))
    records = list(stream(paths, baseline, period, len(rows), missing,
                          windows_s=windows_s, consecutive=consecutive, limit_rad=limit_rad,
                          limit_K=limit_K, drift_floor_rad=drift_floor_rad,
                          max_far_loss_J=max_far_loss_J, limit_m=limit_m))
    first = next((r["cycle"] for r in records if r["repeatable"]), None)
    possible = records[-1]["possible_pairs"]
    confirmed = records[-1]["confirmed_pairs"]
    return dict(rows=records, first_confirmed_cycle=first,
                deadline_failed=int(possible < consecutive),
                deadline_unconfirmed=int(confirmed < consecutive),
                unavailable_fraction=sum(g["unavailable"] for r in records for g in r["gates"])
                / (len(rows)*len(windows_s)))


def stream(paths, baseline, period, cycles, missing, *, windows_s, consecutive, limit_rad,
           limit_K, drift_floor_rad, max_far_loss_J, limit_m=None, _prior=None):
    """Consume one period and its comparison to the previous period at a time."""
    def valid(x):
        return type(x) in (int, float) and math.isfinite(x) and x >= 0

    if (type(consecutive) is not int or not 1 <= consecutive < cycles
            or (limit_m is not None and not valid(limit_m))
            or not all(map(valid, (limit_rad, limit_K, drift_floor_rad, max_far_loss_J)))
            or not isinstance(windows_s, list) or not windows_s):
        raise ValueError("use nonnegative phase limits, windows_s and 1 <= consecutive < cycles")
    for window in windows_s:
        if (not isinstance(window, (list, tuple)) or len(window) != 2
                or not all(map(valid, window)) or not window[0] < window[1] <= period):
            raise ValueError("keep windows_s inside one period from seating")

    confirmed = possible = 0
    start_cycle = 0
    if _prior is not None:
        last_row = _prior
        start_cycle = last_row["cycle"]
        confirmed,possible = last_row["confirmed_pairs"],last_row["possible_pairs"]
    for n, (path, reference, row) in enumerate(paths,start_cycle):
        start = path[0]["time_s"]
        intervals = [[start+a, path[-1]["time_s"] if b == period else start+b]
                     for a, b in windows_s]
        gates = _expose(path, reference, baseline,
                        [dict(near_s=w, far_s=w) for w in intervals])
        failed = n > 0 and row["previous"]["max_delta_K"] > limit_K
        if n and limit_m is not None:
            failed |= row["previous"]["max_delta_m"] > limit_m
        physical = not failed if n else None
        complete = True
        for k, (gate, (lo, hi)) in enumerate(zip(gates, intervals)):
            # Each contributing linear segment needs both endpoints.
            unavailable = any(a["time_s"] < hi and b["time_s"] > lo and
                              (a["time_s"] in missing or b["time_s"] in missing)
                              for a, b in zip(path, path[1:]))
            current = None if unavailable else gate["reading_rad"]
            if not unavailable and (not gate["detected"] or gate["far"]["missed_J"] > max_far_loss_J):
                failed = True
            change = None
            runs = [0, 0]
            if n:
                last = last_row["gates"][k]
                # Physical qualification uses simulated signals even across missing observations.
                now, before = gate["reading_rad"], last["reading_rad"]
                physical = bool(physical and now is not None and before is not None
                                and gate["far"]["missed_J"] <= max_far_loss_J
                                and math.dist(now, before) <= limit_rad)
                previous = last["observed_rad"]
                if previous is not None and current is not None:
                    change = [x-y for x, y in zip(current, previous)]
                    failed |= math.hypot(*change) > limit_rad
                    runs = [_sign_run(d, r, drift_floor_rad)
                            for d, r in zip(change, last["signed_run"])]
                else:
                    complete = False
            gate.update(unavailable=unavailable, observed_rad=current, delta_rad=change,
                        signed_run=runs)
        if n:
            possible = 0 if failed else possible+1
            confirmed = 0 if failed or not complete else confirmed+1

        last_row = dict(cycle=n+1, gates=gates, physical_pair=physical, confirmed_pairs=confirmed,
                            possible_pairs=possible, repeatable=confirmed >= consecutive)
        yield last_row
