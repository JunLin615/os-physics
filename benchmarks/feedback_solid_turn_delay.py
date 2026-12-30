"""Ramp across a moving power turn, then hold without resetting temperatures."""
import argparse
import json

import numpy as np

from .feedback_solid_adaptive import refine
from .feedback_solid_bdf import advance
from .feedback_solid_bdf_coupled import advance as coupled
from .feedback_solid_dual_clip import paired
from .feedback_solid_intersections import basis
from .feedback_solid_paired_turn import graded_prism, study
from .feedback_solid_select import integrate
from .feedback_solid_trace_growth import transient_model


def passages(times, data, threshold):
    """Keep every sign change or sampled hit without interpolating the event."""
    result = []
    for i, value in enumerate(data):
        if value == threshold:
            result.append([times[i], times[i]])
        elif i and min(value, data[i-1]) < threshold < max(value, data[i-1]):
            result.append([times[i-1], times[i]])
    return result


def track(turn, duration, counts, method="exponential", tolerance=None, levels=6,
          event_step_s=None):
    if event_step_s is not None and (tolerance is None or not 0 < event_step_s < np.inf):
        raise ValueError("positive finite event step requires local temperature tolerance")
    stepper = {"exponential": integrate, "bdf2": advance, "coupled": coupled}[method]
    if not 0 < duration < np.inf:
        raise ValueError("positive duration required")
    if "unresolved" in turn:
        return dict(unresolved=turn["unresolved"])
    case = graded_prism(turn["n"], turn["depth"], turn["horizontal"], turn["vertical"])
    x = np.asarray(case["structure"]["nodes_m"])
    if not np.array_equal(x, turn["nodes_m"]):
        raise ValueError("turn coordinates mismatch")
    pair = turn["pair"]
    H, C, free, heat, _ = transient_model(pair, case=case, lighting=paired(case))
    center, _, odd = basis(x[free])
    node = int(free[center])
    threshold = 300.+turn["moving"]["rise_K"][turn["active_nodes"].index(node)]
    start = pair["incident_W"]
    target = 2*turn["moving"]["incident_W"]-start
    if not 0 < target < np.inf:
        raise ValueError("positive target power required")
    paths = []
    for state in pair["candidates"]:
        initial = np.array(state["temperature_K"])[free]-300.
        for count in counts:
            times = [0.]
            samples = [float(initial[center]+300.)]
            row = dict(steps_per_leg=count, times_s=times, midpoint_K=samples, legs=[])
            if tolerance is not None:
                row["blocks_per_leg"] = row.pop("steps_per_leg")
                row.update(tolerance_K=tolerance, levels=levels, attempts=[])
            paths.append(row)
            current = initial
            try:
                if abs(H @ current-heat(current)).max() > 1e-9:
                    raise ValueError("starting heat imbalance")
                for leg, previous in enumerate((start, target)):
                    def observe(i, d):
                        times.append(float(duration*(leg+i/count)))
                        samples.append(float(300.+d[center]))

                    options = dict(scales=(previous/start, target/start), observe=observe)
                    if tolerance is None:
                        current, info = stepper(current, H, C, heat, duration, count, **options)
                    else:
                        if event_step_s is not None:
                            row["event_step_s"] = event_step_s
                            options.update(event=lambda d: (300.+d[center])-threshold,
                                           event_step_s=event_step_s)
                        attempts = []
                        row["attempts"].append(attempts)
                        current, info = refine(stepper, current, H, C, heat, duration, count,
                                               tolerance=tolerance, levels=levels, attempts=attempts,
                                               **options)
                    info.update(odd_norm_K=float(np.linalg.norm(odd.T @ current)),
                                peak_K=float(300.+current.max()),
                                imbalance_W=float(abs(heat(current)*(target/start)-H @ current).max()))
                    row["legs"].append(info)
            except (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError) as exc:
                row["unresolved"] = str(exc)
            row["passages_s"] = passages(times, samples, threshold)
    return dict(method=method, start_W=start, target_W=target, ramp_s=duration, hold_s=duration,
                power_crossing_s=duration/2, threshold_K=threshold, paths=paths)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key, default in (("n", 6), ("depth", 4), ("order", 3), ("rise", 11.),
                         ("offset", .01), ("horizontal", 1.), ("vertical", 2.)):
        p.add_argument("--"+key, type=type(default), default=default)
    p.add_argument("--method", choices=("exponential", "bdf2", "coupled"), default="exponential")
    p.add_argument("--tolerance", type=float)
    p.add_argument("--event-step-s", type=float)
    p.add_argument("--levels", type=int, default=6)
    p.add_argument("--duration", type=float, default=.001)
    p.add_argument("--counts", type=int, nargs="+", default=[16, 32])
    args = vars(p.parse_args())
    method = args.pop("method")
    event_step = args.pop("event_step_s")
    tolerance, levels = args.pop("tolerance"), args.pop("levels")
    duration, counts = args.pop("duration"), args.pop("counts")
    try:
        turn = study(**args)
        result = dict(turn=turn, transient=track(turn, duration, counts, method, tolerance, levels, event_step))
    except (ValueError, ArithmeticError, RuntimeError, np.linalg.LinAlgError) as exc:
        result = dict(args, method=method, duration=duration, counts=counts, tolerance=tolerance,
                      levels=levels, event_step_s=event_step, unresolved=str(exc))
    print(json.dumps(result, allow_nan=False))
