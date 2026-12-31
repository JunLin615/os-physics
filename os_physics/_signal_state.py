"""Discrete detection evidence separate from ordinary numeric moments."""
import math
import numpy as np


def extract(specs, result):
    from .study import read
    if not isinstance(specs, dict) or not specs:
        raise ValueError("signals maps result paths to channel settings")
    output = {}
    for path, spec in specs.items():
        if (not isinstance(spec, dict) or set(spec)-{"observed", "holdout", "gate", "false_positive", "false_negative"} != {"value", "unit"}
                or not isinstance(spec["unit"], str) or not spec["unit"].strip()
                or ("observed" in spec and "holdout" in spec)
                or spec.get("observed", "missing") not in ("detected", "lost", "missing")
                or spec.get("holdout", "lost") not in ("detected", "lost")):
            raise ValueError("give signal value path, unit and optional observed or holdout status")
        row = read(result, path)
        seen = row["detected"]
        value = read(row, spec["value"])
        if type(seen) is not bool or seen != (value is not None):
            raise ValueError("signal needs boolean detected and null value only on loss")
        if seen:
            numbers = value if isinstance(value, list) else [value]
            if not numbers or any(type(v) not in (float, int) or not math.isfinite(v) for v in numbers):
                raise ValueError("detected signals need finite scalar or vector values")
        output[path] = dict(detected=seen, value=value)
    return output


def likelihood(specs, rows, rounds=None, *, gates=None):
    """Marginalize one common electronic enable per group and round."""
    logp = np.zeros(len(rows))
    if rounds is None:
        rounds = [{key: spec.get("observed", "missing") for key, spec in specs.items()}]
    elif any("observed" in spec for spec in specs.values()):
        raise ValueError("put observations in signal_rounds only")
    probabilities = {}
    for key, spec in specs.items():
        if "gate" in spec:
            gate = spec["gate"]
            if (not isinstance(gate, dict) or set(gate) != {"name", "enable_probability"}
                    or not isinstance(gate["name"], str) or not gate["name"].strip()
                    or type(gate["enable_probability"]) not in (int, float)
                    or not 0 <= gate["enable_probability"] <= 1
                    or probabilities.setdefault(gate["name"], gate["enable_probability"])
                    != gate["enable_probability"]):
                raise ValueError("give a consistent named gate enable_probability in [0,1]")
        for name in ("false_positive", "false_negative"):
            p = spec.get(name, 0.)
            if type(p) not in (float, int) or not 0 <= p <= 1:
                raise ValueError("label error probabilities must be in [0,1]")
    for row in rounds:
        if not isinstance(row, dict) or set(row)-set(specs):
            raise ValueError("signal_rounds needs known signal paths")
        enabled = {name: np.zeros(len(rows)) for name in probabilities}
        forced = set()
        for key, label in row.items():
            if label == "missing":
                continue
            spec = specs[key]
            if "holdout" in spec or label not in ("lost", "detected"):
                raise ValueError("exclude holdout and use detected, lost or missing")
            truth = np.array([r[key]["detected"] for r in rows])
            error = np.where(truth, spec.get("false_negative", 0.), spec.get("false_positive", 0.))
            with np.errstate(divide="ignore"):
                term = np.where(truth == (label == "detected"), np.log1p(-error), np.log(error))
            if "gate" not in spec:
                logp += term
            else:
                name = spec["gate"]["name"]
                enabled[name] += term
                if label == "detected":
                    forced.add(name)
        if gates is not None and probabilities:
            gates.append({})
        for name, probability in probabilities.items():
            with np.errstate(divide="ignore", invalid="ignore"):
                on = enabled[name]+np.log(probability)
                off = -np.inf if name in forced else np.log1p(-probability)
                marginal = np.logaddexp(on, off)
                logp += marginal
                if gates is not None:
                    gates[-1][name] = np.where(np.isfinite(marginal), np.exp(on-marginal), 0.)
    return logp


def summarize(specs, rows, prior, paired=None, rounds=None, joint=None, *, history=None):
    from scipy.special import logsumexp
    masks = {key: np.asarray([row[key]["detected"] for row in rows]) for key in specs}
    gates = []
    if history is None:
        labels = likelihood(specs, rows, rounds, gates=gates)
    else:
        labels, gates, predictions = history
    scores = np.log(prior)+labels
    logmass = logsumexp(scores)
    possible = np.isfinite(logmass)
    mass = math.exp(logmass)
    weights = np.exp(scores-logmass) if possible else None
    if possible and np.all((labels == 0) | np.isneginf(labels)):
        # Preserve exact-label behavior including unchanged prior entries.
        mass = math.fsum(prior[labels == 0])
        weights = prior*(labels == 0)/mass
        logmass = math.log(mass)
    if joint is not None:
        weights = np.asarray(joint["probabilities"])
    output = dict(samples=rows, evidence_probability=mass, channels={},
                  status="conditioned" if possible else "incompatible",
                  log_evidence_probability=float(logmass) if possible else None,
                  joint=joint is not None,
                  probabilities=None if weights is None else weights.tolist())
    if gates and weights is not None:
        output["gate_enable_posterior"] = [
            {name: float(weights @ conditional) for name, conditional in row.items()} for row in gates]
    if paired is not None:
        output["paired_samples"] = paired

    def stats(key, data, hits, w, future=False):
        p = math.fsum(w[hits])
        mean = None
        if p:
            values = np.asarray([r[key]["value"] for r, hit in zip(data, hits) if hit], float)
            mean = np.asarray((w[hits]/p) @ values).tolist()
        fp = specs[key].get("false_positive", 0.)
        fn = specs[key].get("false_negative", 0.)
        enable = specs[key].get("gate", {}).get("enable_probability", 1.)
        reported = enable*((1-fn)*p+fp*math.fsum(w[~hits]))
        if future and history is not None:
            reported = float(w @ predictions[key][np.arange(len(w)), hits.astype(int)])
        return dict(detected_probability=p, mean_given_detection=mean,
                    reported_probability=reported)

    for key, spec in specs.items():
        hits = masks[key]
        report = dict(**spec, prior=stats(key, rows, hits, prior))
        output["channels"][key] = report
        if weights is not None:
            current = stats(key, rows, hits, weights, True)
            report["posterior"] = current
            if "holdout" in spec:
                current["brier"] = (current["reported_probability"]-int(spec["holdout"]=="detected"))**2
            if paired is not None:
                other = np.asarray([row[key]["detected"] for row in paired])
                report["paired"] = dict(**stats(key, paired, other, weights, True),
                                        recovered_probability=math.fsum(weights[other & ~hits]),
                                        dropped_probability=math.fsum(weights[hits & ~other]))
    return output
