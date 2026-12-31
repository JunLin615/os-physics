"""Discrete detection evidence separate from ordinary numeric moments."""
import math
import numpy as np


def extract(specs, result):
    from .study import read
    if not isinstance(specs, dict) or not specs:
        raise ValueError("signals maps result paths to channel settings")
    output = {}
    for path, spec in specs.items():
        if (not isinstance(spec, dict) or set(spec)-{"observed", "holdout"} != {"value", "unit"}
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


def summarize(specs, rows, prior, paired=None):
    masks = {key: np.asarray([row[key]["detected"] for row in rows]) for key in specs}
    match = np.ones(len(rows), bool)
    for key, spec in specs.items():
        observed = spec.get("observed", "missing")
        if observed != "missing":
            match &= masks[key] == (observed == "detected")
    mass = math.fsum(prior[match])
    weights = prior*match/mass if mass else None
    output = dict(samples=rows, evidence_probability=mass, channels={},
                  status="conditioned" if mass else "incompatible",
                  probabilities=None if weights is None else weights.tolist())
    if paired is not None:
        output["paired_samples"] = paired

    def stats(key, data, hits, w):
        p = math.fsum(w[hits])
        mean = None
        if p:
            values = np.asarray([r[key]["value"] for r, hit in zip(data, hits) if hit], float)
            mean = np.asarray((w[hits]/p) @ values).tolist()
        return dict(detected_probability=p, mean_given_detection=mean)

    for key, spec in specs.items():
        hits = masks[key]
        report = dict(**spec, prior=stats(key, rows, hits, prior))
        output["channels"][key] = report
        if weights is not None:
            current = stats(key, rows, hits, weights)
            report["posterior"] = current
            if "holdout" in spec:
                current["brier"] = (current["detected_probability"]-int(spec["holdout"]=="detected"))**2
            if paired is not None:
                other = np.asarray([row[key]["detected"] for row in paired])
                report["paired"] = dict(**stats(key, paired, other, weights),
                                        recovered_probability=math.fsum(weights[other & ~hits]),
                                        dropped_probability=math.fsum(weights[hits & ~other]))
    return output
