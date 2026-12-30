"""Replay a fixed warm guess from the cold untied coupon under time refinement."""
import argparse
import json

import numpy as np

from os_physics import solve
from .shoe_face import equations, study
from .shoe_folds import coupon
from .shoe_tree import FAILURES


def replay(trial_K, parts, duration_s=2.5, relaxation=1.):
    """Use the same end guess once. Never impose it as an initial state."""
    if type(parts) is not int or parts < 1 or not 0 < duration_s < np.inf:
        raise ValueError("positive integer parts and finite positive duration required")
    model = coupon()
    model.pop("isothermal_groups")
    times = np.linspace(0., duration_s, parts+1).tolist()
    model.update(fixed_K={}, times_s=times)
    model["stop_feedback"].update(first_trial_K=trial_K, relaxation=relaxation)
    row = dict(parts=parts, duration_s=duration_s, relaxation=relaxation, first_trial_K=trial_K)
    try:
        fields = solve(model)
    except FAILURES as exc:
        return dict(row, unresolved=str(exc), failed_interval=getattr(exc, "interval", None))
    history = np.array(fields["history_K"])-300
    steps = []
    for i, interval in enumerate(fields["intervals"]):
        dt = times[i+1]-times[i]
        balance = equations(history[i])
        residual, power, area = balance(history[i+1], dt)
        # Test the implied straight path in both half-step balances.
        mid = .5*(history[i]+history[i+1])
        left, _, mid_area = balance(mid, dt/2)
        right, _, _ = equations(mid)(history[i+1], dt/2)
        steps.append(dict(time_s=times[i+1], area_m2=area, inward_J=dt*sum(power),
                          midpoint_area_m2=mid_area, first_half_J=left.tolist(),
                          second_half_J=right.tolist(), imbalance_J=interval["imbalance_J"], residual_J=residual.tolist(),
                          iterations=len(interval["stop_feedback"]["trace_Pa"]),
                          max_departure_K=max(abs(history[i+1]))))
    return dict(row, steps=steps, end_K=fields["temperature_K"],
                max_local_J=max(abs(x) for step in steps for x in step["residual_J"]),
                max_half_J=max(abs(x) for step in steps for side in ("first_half_J", "second_half_J")
                               for x in step[side]),
                peak_departure_K=max(step["max_departure_K"] for step in steps),
                inward_J=sum(step["inward_J"] for step in steps))


def compare(parts=(1, 2, 4), relaxation=1.):
    for index, trial in enumerate(study()["trials"]):
        if "end_K" not in trial:
            yield dict(seed=index, unresolved=trial["unresolved"])
            continue
        for n in parts:
            yield dict(seed=index, **replay(trial["end_K"], n, relaxation=relaxation))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parts", type=int, nargs="+", default=[1, 2, 4])
    parser.add_argument("--relaxation", type=float, default=1.)
    parser.add_argument("--emit", type=int, help="emit a stop_starts request with this many steps")
    args = vars(parser.parse_args())
    count = args.pop("emit")
    if count is None:
        for case in compare(**args):
            print(json.dumps(case, allow_nan=False), flush=True)
    else:
        if count < 1:
            parser.error("positive step count required")
        model = coupon()
        model.pop("isothermal_groups")
        model.update(fixed_K={}, times_s=np.linspace(0., 2.5, count+1).tolist())
        model["stop_feedback"]["relaxation"] = args["relaxation"]
        trials = study()["trials"]
        if any("end_K" not in row for row in trials):
            parser.error("unresolved dense initial fields")
        print(json.dumps(dict(model=model, first_trials_K=[row["end_K"] for row in trials]),
                         allow_nan=False))
