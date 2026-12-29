"""Cooling cube with exact pressure feedback, lift-off time and two-point readout."""
import json
import math
import sys

from os_physics import solve

if __package__:
    from .transient_contact import decay
else:
    from transient_contact import decay


OPEN_S = 60 * math.log(8 / 7)


def cooling(n, tolerance_K=1e-9):
    case = decay(n)
    case["metadata"]["source"] = "synthetic thermal release of node 1"
    case["thermal"]["times_s"] = [16 * i / n for i in range(n + 1)]
    case["structure"]["fixed"].remove(3)  # node 1, x translation
    case["structure"]["materials"][0]["alpha_per_K"] = 6e-5
    case["patches"][0].update(gap_m=5e-7, preload_Pa=0, slope_W_KN=.05)
    case["tolerance_K"] = tolerance_K
    return case


def exact_K(t):
    if t <= OPEN_S:
        return 300 + 1 / (.7 * math.exp(t / 60) - .6)
    return 300 + 5 * math.exp(-(t - OPEN_S) / 15)


def angle_rad(temp_K):
    free = 1e-7 * (temp_K - 300)
    dx = free - .4 * max(0., free - 5e-7)
    return math.atan2(-dx, .01)


def backward_K(initial_K, dt):
    """Independent scalar backward Euler step via the positive quadratic root."""
    previous = initial_K - 300
    opened = previous / (1 + dt / 15)
    if opened <= 5:
        return 300 + opened
    b = 1 + dt / 60
    return 300 + 2 * previous / (b + math.sqrt(b*b + .04 * dt * previous))


def errors(step, backward):
    """Signed error split at one common endpoint, in SI."""
    t = step["time_s"]
    temp = step["temperature_K"][1]
    disp = step["structure"]["displacement_m"]
    measured = math.atan2(disp[5][0] - disp[1][0], .01)
    exact = exact_K(t)
    predicted = angle_rad(temp)
    return dict(time_s=t, temperature_error_K=temp - exact,
                angle_rad=measured, reference_rad=angle_rad(exact),
                time_rad=angle_rad(backward) - angle_rad(exact),
                coupling_rad=predicted - angle_rad(backward),
                equilibrium_rad=measured - predicted)


def audit(result):
    history = result["history"]
    times = result["times_s"]
    opening = next(i for i, s in enumerate(history) if max(s["pressure_Pa"]) == 0.)
    backward = 310.
    samples = []
    for t0, step in zip(times, history):
        backward = backward_K(backward, step["time_s"] - t0)
        if step["time_s"] in (4, 8, 12, 16):
            samples.append(errors(step, backward))
    return dict(n=len(history), exact_open_s=OPEN_S,
                computed_open_interval_s=times[opening:opening + 2],
                passes=sum(len(s["iterations"]) for s in history),
                worst_imbalance_J=max(abs(s["imbalance_J"]) for s in history),
                samples=samples)


if __name__ == "__main__":
    if len(sys.argv) == 2:
        print(json.dumps(cooling(int(sys.argv[1]))))
    else:
        for n in (8, 16, 32, 64):
            print(json.dumps(audit(solve(cooling(n)))))
