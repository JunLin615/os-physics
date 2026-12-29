"""Compare complete transient local-feedback trajectories from pressure seeds."""
from copy import deepcopy
from itertools import combinations

import numpy as np

from . import solve


def compare(model, initial_Pa, restart=None):
    """Change only the initial iteration guess, never the initial temperature."""
    case = deepcopy(model)
    if not isinstance(case, dict) or case.get("kind") not in ("parts", "assembly"):
        raise ValueError("supply a parts or assembly model")
    assembly = case["kind"] == "assembly"
    spec = (case if assembly else case["thermal"]).get("stop_feedback")
    if not isinstance(spec, dict) or "slope_W_m2K_Pa" not in spec:
        raise ValueError("supply local pressure feedback")
    if (not isinstance(initial_Pa, list) or len(initial_Pa) < 2
            or any(type(p) not in (float, int) or not 0 <= p < np.inf for p in initial_Pa)
            or len(set(initial_Pa)) != len(initial_Pa)):
        raise ValueError("supply at least two distinct nonnegative initial pressures")
    if restart is not None:
        if not assembly or not isinstance(restart, dict):
            raise ValueError("restart requires an assembly and restart settings")
        return _restart(case, initial_Pa, **restart)
    return _compare(case, initial_Pa, assembly)[0]


def _compare(case, initial_Pa, assembly=True):
    spec = (case if assembly else case["thermal"])["stop_feedback"]
    trials, histories, pairs = [], {}, []
    for i, pressure in enumerate(initial_Pa):
        spec["initial_Pa"] = pressure
        trial = dict(initial_Pa=pressure)
        trials.append(trial)
        try:
            result = solve(case)
        except (RuntimeError, ValueError) as exc:
            trial["unresolved"] = str(exc)
            continue
        fields = result if assembly else result["fields"]
        rows = [r["stop_feedback"] for r in fields["intervals"]]
        histories[i] = np.asarray(fields["history_K"])
        trial.update(mean_temperature_K=[r["mean_temperature_K"] for r in rows],
                     compression_N=[r["compression_N"] for r in rows],
                     heat_J=[r["heat_J"] for r in rows],
                     iterations=[len(r["trace_Pa"]) for r in rows])
    for i, j in combinations(histories, 2):
        diff = abs(histories[i]-histories[j])
        index, node = np.unravel_index(diff.argmax(), diff.shape)
        pairs.append(dict(trials=[i, j], peak_difference_K=float(diff.max()),
                          sample=int(index), node=int(node),
                          peak_difference_N=float(np.max(abs(np.subtract(
                              trials[i]["compression_N"], trials[j]["compression_N"]))))))
    return dict(trials=trials, pairs=pairs, solved=len(histories)), histories


def _restart(case, seeds, *, depth, spread_K, spread_N):
    """Resolve a static-boundary cooling/heating case from several guesses per step."""
    if (type(depth) is not int or depth < 0 or
            any(type(v) not in (float, int) or not 0 <= v < np.inf for v in (spread_K, spread_N))):
        raise ValueError("use nonnegative depth and finite nonnegative pressure-start spreads")
    if any(case.get(k) for k in ("fixed_K", "thermal_baths", "radiation", "additional_sources",
                                  "thermometers", "thermal_interfaces", "thermal_straps",
                                  "cavities", "stop_crossings")) or case.get("absorption") is not None:
        raise ValueError("restart requires only a local stop bath and no other drives or sensors")
    times = np.asarray(case.get("times_s"), float)
    if (times.ndim != 1 or len(times) < 2 or not np.isfinite(times).all()
            or times[0] != 0 or np.any(np.diff(times) <= 0)):
        raise ValueError("restart needs increasing times from zero")
    state = case.get("initial_K")
    if state is None:
        raise ValueError("restart needs initial_K")
    case.pop("snapshot_indices", None)
    case.pop("pose_indices", None)
    attempts, accepted = [], []
    pending = [(a, b, depth) for a, b in reversed(list(zip(times, times[1:])))]
    while pending:
        a, b, budget = pending.pop()
        case.update(initial_K=state, times_s=[0., float(b-a)])
        row, histories = _compare(case, seeds)
        row.update(span_s=[float(a), float(b)])
        attempts.append(row)
        if row["solved"] < len(seeds):
            row["reason"] = "unresolved_start"
        elif any(p["peak_difference_K"] > spread_K or p["peak_difference_N"] > spread_N
                 for p in row["pairs"]):
            row["reason"] = "spread"
        else:
            row["selected_trial"] = 0
            accepted.append(len(attempts)-1)
            state = histories[0][-1].tolist()
            continue
        mid = a+(b-a)/2
        if not budget or not a < mid < b:
            return dict(complete=False, attempts=attempts, accepted=accepted, stopped_s=float(a))
        pending.extend([(mid, b, budget-1), (a, mid, budget-1)])
    return dict(complete=True, attempts=attempts, accepted=accepted, temperature_K=state,
                heat_J=sum(attempts[i]["trials"][0]["heat_J"][0] for i in accepted))
