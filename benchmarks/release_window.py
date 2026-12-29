"""Compare offline local refinement schedules for the synthetic cooling cube."""
from bisect import bisect_left
import json
import math
import sys

from os_physics import solve

if __package__:
    from .contact_pointing import OPEN_S, angle_rad, audit, cooling, exact_K
else:
    from contact_pointing import OPEN_S, angle_rad, audit, cooling, exact_K


def schedule(mode):
    """Allocate 16 extra steps relative to a one-second pilot grid."""
    intervals = {
        "pilot": [1] * 16,
        "uniform": [2] * 16,
        "local": [1] * 7 + [5] * 4 + [1] * 5,
        "early": [3] * 8 + [1] * 8,
    }[mode]
    times = [i + j / n for i, n in enumerate(intervals) for j in range(n)] + [16.]
    case = cooling(len(times) - 1)
    case["thermal"]["times_s"] = times
    return case


def crossing(times, temperature):
    """First downward crossing of the known 305 K release threshold."""
    i = next(i for i, temp in enumerate(temperature) if temp <= 305.)
    left, right = temperature[i-1:i+1]
    return times[i-1] + (times[i] - times[i-1]) * (left - 305.) / (left - right)


def observe(times, angles, target):
    i = bisect_left(times, target)
    fraction = (target - times[i-1]) / (times[i] - times[i-1])
    return angles[i-1] + fraction * (angles[i] - angles[i-1])


def compare(result):
    history = result["history"]
    times = result["times_s"]
    summary = audit(result)
    exact = [exact_K(t) for t in times]
    computed = result["initial_K"][1:2] + [s["temperature_K"][1] for s in history]
    bracket = summary["computed_open_interval_s"]
    reference = list(map(angle_rad, exact))
    angles = [reference[0]]
    for step in history:
        u = step["structure"]["displacement_m"]
        angles.append(math.atan2(u[5][0] - u[1][0], .01))
    # A fixed asynchronous detector read inside the opening interval of the pilot.
    target = 8.25
    ideal = observe(times, reference, target)
    return dict(n=len(history), passes=summary["passes"],
                interval_s=bracket, first_open_error_s=bracket[1] - OPEN_S,
                interpolation_only_s=crossing(times, exact) - OPEN_S,
                interpolated_error_s=crossing(times, computed) - OPEN_S,
                sample_s=target, interpolation_only_rad=ideal - angle_rad(exact_K(target)),
                propagated_rad=observe(times, angles, target) - ideal,
                endpoint_12s_error_rad=angles[times.index(12.)] - angle_rad(exact_K(12.)))


if __name__ == "__main__":
    if len(sys.argv) == 2:
        print(json.dumps(schedule(sys.argv[1])))
    else:
        for mode in ("pilot", "uniform", "local", "early"):
            print(json.dumps(dict(mode=mode, **compare(solve(schedule(mode))))))
