"""Replay tangential work on a fixed sampled solid path during withdrawal."""
import argparse
import json

import numpy as np

from os_physics import surface_contact
from .shoe_solid import case


def replay(history, weights, patch, subdivisions):
    """Linear relative motion per interval, no structural or thermal feedback."""
    if type(subdivisions) is not int or subdivisions < 1 or len(history) < 2:
        raise ValueError("positive substeps and at least two states required")
    if any(h["resultants"][0]["pair_audit"]["exceeded"] for h in history):
        raise ValueError("material pair limit exceeded")
    kt = patch["kt_Pa_m"]
    scale = patch["mu"]*patch["kn_Pa_m"]
    area = np.asarray(weights)
    shear = np.array(history[0]["shear_Pa"])
    stored = .5*area @ np.sum(shear**2, axis=1)/kt
    work = loss = penalty = 0.
    for a, b in zip(history, history[1:]):
        start = np.array(a["effective_gap_m"])
        end = np.array(b["effective_gap_m"])
        dx = (np.array(b["pair_offset_m"])-a["pair_offset_m"])/subdivisions
        for j in range(1, subdivisions+1):
            gap = ((subdivisions-j)*start + j*end)/subdivisions
            cap = scale*np.maximum(0., -gap)
            trial = shear-kt*dx
            norm = np.linalg.norm(trial, axis=1)
            updated = trial*np.minimum(1., cap/np.where(norm > 0., norm, 1.))[:, None]
            work -= area @ np.sum(updated*dx, axis=1)
            loss += area @ (cap*np.maximum(0., norm-cap))/kt
            penalty += .5*area @ np.sum((updated-shear)**2, axis=1)/kt
            shear = updated
    change = .5*area @ np.sum(shear**2, axis=1)/kt-stored
    return dict(subdivisions=subdivisions, loss_J=loss, work_J=work, storage_change_J=change,
                penalty_J=penalty, residual_J=work-change-loss-penalty)


def compare(n, divisions=2, level=1, preload=4, limit_m=2e-6, substeps=(1, 8, 64), returns=None):
    """Fix prehistory, vary only time resolution of the withdrawal."""
    data = case(divisions, level, preload)
    drive = case(divisions, level, n)
    data["steps"] = data["steps"][:preload+1]+drive["steps"][n+1:2*n+1]
    times = data["thermal"]["times_s"][:preload+2]+drive["thermal"]["times_s"][n+2:2*n+2]
    data["thermal"]["times_s"] = times
    row = dict(n=n, divisions=divisions, level=level, preload=preload, limit_m=limit_m)
    options = dict(slip_rule="release") if returns is None else dict(slip_substeps=returns)
    row.update(options)
    try:
        result = surface_contact.solve(**data, **options, pair_limit_m=[limit_m])
    except RuntimeError as exc:
        return dict(row, unresolved=str(exc))
    history = result["history"][preload:]
    initial, final = [h["resultants"][0] for h in (history[0], history[-1])]
    row.update(initial_stored_J=initial["shear_elastic_J"], final_closed_m2=final["closed_m2"],
               coupled_loss_J=final["cumulative_slip_work_J"]-initial["cumulative_slip_work_J"],
               start_s=history[0]["time_s"], end_s=history[-1]["time_s"])
    if final["pair_audit"]["exceeded"]:
        return dict(row, unresolved="material pair limit exceeded")
    row["replay"] = [replay(history, result["weight_m2"], data["patches"][0], k) for k in substeps]
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, default=2)
    parser.add_argument("--level", type=int, default=1)
    parser.add_argument("--preload", type=int, default=4)
    parser.add_argument("--steps", type=int, nargs="+", default=[2, 4, 8, 16])
    parser.add_argument("--substeps", type=int, nargs="+", default=[1, 8, 64])
    parser.add_argument("--returns", type=int)
    parser.add_argument("--limit-m", type=float, default=2e-6)
    args = vars(parser.parse_args())
    for n in args.pop("steps"):
        print(json.dumps(compare(n, **args), allow_nan=False))
