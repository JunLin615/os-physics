"""Integrate shared beta error rates over persistent common trigger histories."""
import math

import numpy as np


def _group(keys, specs, sample, rounds, calibration, enable, persistence):
    # Sufficient statistics per channel count enabled errors and correct labels.
    # A draw has one fixed physical truth, so only one of its two rates updates.
    truth = [sample[k]["detected"] for k in keys]
    rates = ["false_negative" if flag else "false_positive" for flag in truth]

    def error(i, counts, rate):
        key = keys[i]
        if key not in calibration:
            return specs[key].get(rate, 0.)
        a, b = calibration[key][rate]["posterior"]
        if rate == rates[i]:
            a += counts[2*i]
            b += counts[2*i+1]
        return a/(a+b)

    def chance(last):
        if last is None:
            return enable
        return persistence*last+(1-persistence)*enable

    states = {(None, (0,)*(2*len(keys))): (0., np.zeros(len(rounds)))}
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
                    bad = truth[i] != detected
                    risk = error(i, counts, rates[i])
                    if (bad and risk == 0) or (not bad and risk == 1):
                        break
                    weight += math.log(risk) if bad else math.log1p(-risk)
                    if key in calibration:
                        new[2*i+int(not bad)] += 1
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


def integrate(specs, rows, rounds, calibration, persistence):
    from ._signal_state import likelihood
    # Apply the same label, gate and holdout validation as fixed-rate inference.
    likelihood(specs, rows, rounds)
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
            _group(keys, specs, sample, rounds, calibration, enable, persistence.get(gate, 0.))
            for sample in rows])
        labels += scores
        if gate is not None:
            for target, values in zip(gates, np.array(history).T):
                target[gate] = values
        for key, values in zip(keys, np.array(future).transpose(1, 0, 2)):
            predictions[key] = values
    return labels, gates, predictions
