"""Integrate shared beta error rates over persistent common trigger histories."""
import math

import numpy as np


def _group(keys, specs, sample, rounds, calibration, enable, persistence, *, retain=False, paths=None):
    # Sufficient statistics per channel count enabled errors and correct labels.
    # Keep separate beta counts for true loss and true detection.
    paths = paths or {}

    def error(i, counts, rate):
        key = keys[i]
        if key not in calibration:
            return specs[key].get(rate, 0.)
        a, b = calibration[key][rate]["posterior"]
        offset = 4*i+2*int(rate == "false_negative")
        a += counts[offset]
        b += counts[offset+1]
        return a/(a+b)

    def chance(last):
        if last is None:
            return enable
        return persistence*last+(1-persistence)*enable

    states = {(None, (0,)*(4*len(keys))): (0., np.zeros(len(rounds)))}
    for t, row in enumerate(rounds):
        updated = {}
        for (last, counts), (score, history) in states.items():
            p = chance(last)
            for on, prob in enumerate((1-p, p)):
                if not prob:
                    continue
                weight = score+math.log(prob)
                new = list(counts)
                for i, key in enumerate(keys):
                    label = row.get(key, "missing")
                    if label == "missing":
                        continue
                    detected = label == "detected"
                    if not on:
                        if detected:
                            break
                        continue
                    truth = paths[key][t] if key in paths else sample[key]["detected"]
                    bad = truth != detected
                    risk = error(i, counts, "false_negative" if truth else "false_positive")
                    if (bad and risk == 0) or (not bad and risk == 1):
                        break
                    weight += math.log(risk) if bad else math.log1p(-risk)
                    if key in calibration:
                        new[4*i+2*int(truth)+int(not bad)] += 1
                else:
                    state = (on, tuple(new))
                    trace = history.copy()
                    trace[t] = on
                    if state in updated:
                        old, past = updated[state]
                        total = float(np.logaddexp(old, weight))
                        trace = math.exp(old-total)*past+math.exp(weight-total)*trace
                        weight = total
                    updated[state] = (weight, trace)
        states = updated
    if retain:
        return states
    history = np.zeros(len(rounds))
    future = np.zeros((len(keys), 2))
    if not states:
        return -math.inf, history, future
    total = float(np.logaddexp.reduce([w for w, _ in states.values()]))
    for (last, counts), (score, trace) in states.items():
        mass = math.exp(score-total)
        history += mass*trace
        for i in range(len(keys)):
            future[i] += mass*chance(last)*np.array(
                [error(i, counts, "false_positive"), 1-error(i, counts, "false_negative")])
    return total, history, future


def integrate(specs, rows, rounds, calibration, persistence, history_truth=None):
    from ._signal_state import likelihood
    # Apply the same label, gate and holdout validation as fixed-rate inference.
    likelihood(specs, rows, rounds)
    if history_truth is not None and (
            not isinstance(history_truth, list) or len(history_truth) != len(rows)
            or any(not isinstance(draw, dict) or set(draw)-set(specs)
                   or any(not isinstance(path, list) or len(path) != len(rounds)
                          or any(type(x) is not bool for x in path) for path in draw.values())
                   for draw in history_truth)):
        raise ValueError("history_truth requires channel paths of booleans per draw and round")
    groups = {}
    for key, spec in specs.items():
        groups.setdefault(spec.get("gate", {}).get("name"), []).append(key)
    if (not isinstance(persistence, dict) or set(persistence)-set(groups)
            or None in persistence or any(type(p) not in (int, float) or not 0 <= p <= 1
                                          for p in persistence.values())):
        raise ValueError("give persistence in [0,1] per known gate")
    gates = [{} for _ in rounds] if set(groups)-{None} else []
    labels = np.zeros(len(rows))
    predictions = {}
    for gate, keys in groups.items():
        enable = specs[keys[0]].get("gate", {}).get("enable_probability", 1.)
        scores, history, future = zip(*[
            _group(keys, specs, sample, rounds, calibration, enable, persistence.get(gate, 0.),
                   paths=None if history_truth is None else history_truth[i])
            for i, sample in enumerate(rows)])
        labels += scores
        if gate is not None:
            for target, values in zip(gates, np.array(history).T):
                target[gate] = values
        for key, values in zip(keys, np.array(future).transpose(1, 0, 2)):
            predictions[key] = values
    return labels, gates, predictions


def first_run(report, job, channel, cycles, consecutive, label, future_truth=None):
    """Propagate posterior enabled counts until the first qualifying run."""
    from collections import defaultdict
    info = report["signals"]
    calibration = report.get("label_calibration", {})
    spec = info["channels"][channel]
    gate = spec.get("gate")
    enable = gate["enable_probability"] if gate else 1.
    rho = job["gate_persistence"].get(gate["name"], 0.) if gate else 0.
    keys = [k for k, s in job["signals"].items() if s.get("gate") == gate]
    i = keys.index(channel)
    first = np.zeros(cycles)
    unresolved = 0.
    for draw, (prior, sample) in enumerate(zip(info["probabilities"], info["samples"])):
        if not prior:
            continue
        states = _group(keys, info["channels"], sample, job["signal_rounds"],
                        calibration, enable, rho, retain=True,
                        paths=info["history_truth"][draw] if "history_truth" in info else None)
        total = float(np.logaddexp.reduce([w for w, _ in states.values()]))
        initial = sample[channel]["detected"]
        trained = channel in calibration
        paths = defaultdict(float)
        for (last, counts), (score, _) in states.items():
            # Independent beta counts for false positives and false negatives.
            paths[last, counts[4*i:4*i+4], 0] += prior*math.exp(score-total)
        for t in range(cycles):
            truth = initial if future_truth is None else future_truth[draw][t]
            offset = 2*int(truth)
            name = "false_negative" if truth else "false_positive"
            if trained:
                a, b = calibration[channel][name]["posterior"]
            updated = defaultdict(float)
            for (last, stats, run), mass in paths.items():
                p = rho*last+(1-rho)*enable
                errors, correct = stats[offset:offset+2]
                risk = ((a+errors)/(a+b+errors+correct) if trained else spec.get(name, 0.))
                for on, bad, prob in ((0, False, 1-p), (1, True, p*risk), (1, False, p*(1-risk))):
                    if not prob:
                        continue
                    seen = bool(on and truth != bad)
                    length = run+1 if seen == (label == "detected") else 0
                    if length == consecutive:
                        first[t] += mass*prob
                    else:
                        next_stats = list(stats)
                        if on and trained:
                            next_stats[offset+int(not bad)] += 1
                        updated[on, tuple(next_stats), length] += mass*prob
            paths = updated
        unresolved += math.fsum(paths.values())
    return dict(channel=channel, label=label, cycles=cycles, consecutive=consecutive,
                first_probability=first.tolist(), by_deadline=math.fsum(first),
                no_run_probability=unresolved)
