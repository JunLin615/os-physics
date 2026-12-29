"""Propagate a discrete joint distribution through a headless SI model."""
from copy import deepcopy
import math

import numpy as np

from . import solve as run_model
from .study import read, _key


def _columns(specification, role):
    if not isinstance(specification, dict) or not specification:
        raise ValueError(f"provide {role} as paths to units")
    columns = []
    for path, unit in specification.items():
        if not isinstance(path, str) or not path.strip() or not isinstance(unit, str) or not unit.strip():
            raise ValueError(f"each {role} entry needs a path and unit")
        columns.append(dict(role=role, path=path, unit=unit))
    return columns


def _number(value):
    if type(value) not in (float, int) or not math.isfinite(value):
        raise ValueError("use finite numeric scalars")
    return value


def solve(*, source, model, parameters, readings, samples, contact_events=None):
    """Evaluate complete, weighted joint samples. Preserve all cross moments."""
    if not isinstance(source, str) or not source.strip():
        raise ValueError("describe the source of probabilities and input values")
    columns = _columns(parameters, "parameter") + _columns(readings, "reading")
    if not isinstance(samples, list) or not samples:
        raise ValueError("provide joint samples")
    weights = []
    for sample in samples:
        if not isinstance(sample, dict) or set(sample) != {"probability", "values"}:
            raise ValueError("each sample requires probability and values")
        if not isinstance(sample["values"], dict) or sample["values"].keys() != parameters.keys():
            raise ValueError("specify every parameter once per sample")
        weights.append(_number(sample["probability"]))
    if min(weights) <= 0 or not math.isclose(math.fsum(weights), 1., rel_tol=1e-12):
        raise ValueError("positive probabilities must sum to one")
    probabilities = np.asarray(weights)/math.fsum(weights)
    if contact_events is not None:
        from . import _event_stats
        _event_stats.validate(model, contact_events, parameters)
    rows, motion, events = [], [], []
    for i, sample in enumerate(samples):
        case = deepcopy(model)
        try:
            seen = set()
            row = []
            for path in parameters:
                head, sep, tail = path.rpartition("/")
                parent = read(case, head) if sep else case
                key = _key(parent, tail)
                if (id(parent), key) in seen:
                    raise ValueError("two paths refer to the same parameter")
                seen.add((id(parent), key))
                _number(parent[key])
                parent[key] = _number(sample["values"][path])
                row.append(parent[key])
            result = run_model(case)
            row.extend(_number(read(result, path)) for path in readings)
            rows.append(row)
            if contact_events is not None:
                events.append(_event_stats.extract(result, contact_events))
            # The random shutter law is conditionally zero-mean at each draw.
            if case["kind"] in ("support_drive", "shutter") and "linear_covariance_rad2" in result:
                motion.append(result["linear_covariance_rad2"])
        except (KeyError, IndexError, TypeError, ArithmeticError, ValueError, RuntimeError) as exc:
            raise ValueError(f"sample {i}: {exc}") from exc

    values = np.asarray(rows, float)
    # Stay centered for small spreads around large offsets.
    reference = values[0]
    shift = probabilities @ (values-reference)
    centered = (values-reference)-shift
    covariance = (centered.T * probabilities) @ centered
    output = dict(source=source, columns=columns, samples=rows, probabilities=probabilities.tolist(),
                  mean=(reference+shift).tolist(), std=np.sqrt(covariance.diagonal()).tolist(),
                  covariance=covariance.tolist())
    if events:
        output["contact_events"] = _event_stats.summarize(contact_events, events, probabilities)
    if motion:
        mixed = np.einsum("i,ijk->jk", probabilities, motion)
        output.update(mixture_covariance_rad2=mixed.tolist(),
                      mixture_rms_rad=np.sqrt(mixed.diagonal()).tolist())
    return output
