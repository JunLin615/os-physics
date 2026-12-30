"""Compare opening work and endpoint heat on the fixed-pair hot shoe."""
import argparse
import json

import numpy as np

from os_physics import surface_contact
from .shoe_solid import case


def compare(n, divisions=2, level=1, limit_m=2e-6):
    data = case(divisions, level, n)
    for rule in ("endpoint", "release"):
        row = dict(n=n, divisions=divisions, level=level, rule=rule, pair_limit_m=limit_m)
        try:
            result = surface_contact.solve(**data, slip_rule=rule, pair_limit_m=[limit_m])
            history = result["history"]
        except RuntimeError as exc:
            yield dict(row, unresolved=str(exc))
            continue
        before = history[n]["resultants"][0]
        last = history[2*n]["resultants"][0]
        opening = stored = 0.
        weights = np.array(result["weight_m2"])
        for a, b in zip(history[n:2*n], history[n+1:2*n+1]):
            released = (np.array(a["pressure_Pa"]) > 0) & (np.array(b["pressure_Pa"]) == 0)
            opening += np.sum(np.array(b["slip_work_J"])[released])
            stress = np.array(a["shear_Pa"])[released]
            stored += weights[released] @ np.sum(stress**2, axis=1)/(2*data["patches"][0]["kt_Pa_m"])
        if history[-1]["resultants"][0]["pair_audit"]["exceeded"]:
            row.update(unresolved="material pair limit exceeded")
        yield dict(row, initial_stored_J=before["shear_elastic_J"], last_closed_stored_J=stored,
                   opening_J=opening, withdrawal_J=last["cumulative_slip_work_J"]-before["cumulative_slip_work_J"],
                   final_closed_m2=last["closed_m2"], peak_K=max(history[2*n]["temperature_K"]),
                   imbalance_J=max(abs(h["imbalance_J"]) for h in history))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, default=2)
    parser.add_argument("--level", type=int, default=1)
    parser.add_argument("--steps", type=int, nargs="+", default=[1, 2, 4, 8])
    parser.add_argument("--limit-m", type=float, default=2e-6)
    args = vars(parser.parse_args())
    for n in args.pop("steps"):
        for row in compare(n, **args):
            print(json.dumps(row, allow_nan=False))
