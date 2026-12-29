"""Compare complete transient local-feedback trajectories from pressure seeds."""
from copy import deepcopy
from itertools import combinations

import numpy as np

from . import solve


def compare(model, initial_Pa):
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
    return dict(trials=trials, pairs=pairs, solved=len(histories))
