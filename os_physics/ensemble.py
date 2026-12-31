"""Propagate a discrete joint distribution through a headless SI model."""
from copy import deepcopy
import math

import numpy as np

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


def solve(*, source, model, parameters, readings, samples, contact_events=None, comparison=None,
          analysis=None, selection=None, signals=None, signal_rounds=None, label_controls=None,
          gate_persistence=None, history_truth=None):
    """Evaluate complete, weighted joint samples. Preserve all cross moments."""
    return _evaluate(None, source=source, model=model, parameters=parameters, readings=readings,
                     samples=samples, contact_events=contact_events, comparison=comparison,
                     analysis=analysis, selection=selection, signals=signals, signal_rounds=signal_rounds,
                     label_controls=label_controls, gate_persistence=gate_persistence,
                     history_truth=history_truth)


def _evaluate(cache, /, *, source, model, parameters, readings, samples, contact_events=None, comparison=None,
          analysis=None, selection=None, signals=None, signal_rounds=None, label_controls=None,
          gate_persistence=None, history_truth=None):
    """Optional call-local cache for a fixed model, sample order and readout list."""
    from .project import run
    if analysis == "ensemble" or (analysis is not None and contact_events is not None):
        raise ValueError("use a non-ensemble analysis without model contact_events")
    if not isinstance(source, str) or not source.strip():
        raise ValueError("describe the source of probabilities and input values")
    if label_controls is not None:
        fit = calibrate_labels(signals, label_controls)
        signals = fit["signals"]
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
    signal_rows = []
    for i, sample in enumerate(samples):
        if cache is not None and i in cache:
            row, channels, vibration, event = cache[i]
            rows.append(row)
            signal_rows.append({key: channels[key] for key in signals})
            if vibration is not None:
                motion.append(vibration)
            if contact_events is not None:
                events.append(event)
            continue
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
            result = run(case, analysis)
            row.extend(_number(read(result, path)) for path in readings)
            rows.append(row)
            if signals is not None:
                from ._signal_state import extract
                signal_rows.append(extract(signals, result))
            if contact_events is not None:
                events.append(_event_stats.extract(result, contact_events))
            # The random shutter law is conditionally zero-mean at each draw.
            if analysis is None and case["kind"] in ("support_drive", "shutter") and "linear_covariance_rad2" in result:
                motion.append(result["linear_covariance_rad2"])
            if cache is not None:
                channels = (extract(cache["capture"], result) if "capture" in cache
                            else signal_rows[-1])
                cache[i] = (row, channels, motion[-1] if motion else None,
                            events[-1] if events else None)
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
    if label_controls is not None:
        output["label_calibration"] = fit["calibration"]
    labels = history = None
    if history_truth is not None and gate_persistence is None:
        raise ValueError("history_truth requires gate_persistence, use {} for independent gates")
    if gate_persistence is not None and signal_rounds is None:
        raise ValueError("gate_persistence requires aligned signal_rounds")
    if signal_rounds is not None:
        from ._signal_state import likelihood
        if (not signals or not isinstance(selection, dict) or not isinstance(signal_rounds, list)
                or not signal_rounds or not isinstance(selection.get("rounds"), list)
                or len(signal_rounds) != len(selection["rounds"])):
            raise ValueError("align signal_rounds with selection.rounds and supply signals")
        if gate_persistence is None:
            labels = likelihood(signals, signal_rows, signal_rounds)
        else:
            from ._signal_history import integrate
            calibration = fit["calibration"] if label_controls is not None else {}
            history = integrate(signals, signal_rows, signal_rounds, calibration, gate_persistence, history_truth)
            labels = history[0]
    if selection is not None:
        from ._sensor_selection import select
        output["selection"] = select(selection, readings, values[:, len(parameters):], probabilities, labels=labels)
    posterior = output.get("selection", {}).get("conditioning")
    if posterior is not None:
        weights = np.asarray(posterior["probabilities"])
        shift = weights @ (values-reference)
        delta = values-reference-shift
        cov = (delta.T*weights) @ delta
        posterior.update(mean=(reference+shift).tolist(), std=np.sqrt(cov.diagonal()).tolist(),
                         covariance=cov.tolist())
    detect = selection is not None and "detection" in selection
    if detect:
        from ._sensor_selection import detection
        baseline = values[:, len(parameters):]
        output["selection"]["detection"] = detection(
            selection, readings, baseline, probabilities, posterior, baseline)
    if comparison is not None:
        other_cache = cache.setdefault("other", {}) if cache is not None else None
        other = _evaluate(other_cache, source=source, model=comparison["model"], parameters=parameters,
                      readings=readings, samples=samples, analysis=analysis,
                      signals=signals)
        if set(comparison) != {"model","criteria"} or not comparison["criteria"]:
            raise ValueError("provide comparison model and nonempty criteria")
        effects = []
        other_values = np.asarray(other["samples"])
        paired = dict(samples=other["samples"], effects=effects)
        if detect:
            paired["detection"] = detection(
                selection, readings, other_values[:, len(parameters):], probabilities, posterior, baseline)
        for path, criterion in comparison["criteria"].items():
            if path not in readings or set(criterion) != {"target", "limit", "tie"}:
                raise ValueError("select a reading and specify target, limit and tie")
            target, limit, tie = (_number(criterion[k]) for k in ("target","limit","tie"))
            if min(limit, tie) < 0:
                raise ValueError("comparison limit and tie must be nonnegative")
            j = len(parameters)+list(readings).index(path)
            metrics = _paired(values[:,j], other_values[:,j], probabilities, target, limit, tie,
                              readings[path])
            if posterior is not None:
                metrics["conditional"] = _paired(values[:,j], other_values[:,j], weights,
                                                 target, limit, tie, readings[path])
            if detect:
                for label, study, data in (("a", output["selection"], values), ("b", paired, other_values)):
                    report = study["detection"]
                    within = np.abs(data[:, j]-target) <= limit
                    passed = np.exp(report["log_probability"]) * within
                    key = "detected_within_"+label
                    metrics[key] = float(probabilities @ passed)
                    if posterior is not None:
                        if "conditional_log_probability" in report:
                            passed = np.exp(report["conditional_log_probability"]) * within
                        metrics["conditional"][key] = float(weights @ passed)
            effects.append(dict(path=path, **metrics))
        output["comparison"] = paired
    if signals is not None:
        from ._signal_state import summarize
        paired_rows = other["signals"]["samples"] if comparison is not None else None
        output["signals"] = summarize(signals, signal_rows, probabilities, paired_rows,
                                      signal_rounds, posterior if labels is not None else None,
                                      history=history)
        if history_truth is not None:
            output["signals"]["history_truth"] = deepcopy(history_truth)
    if events:
        output["contact_events"] = _event_stats.summarize(contact_events, events, probabilities)
    if motion:
        mixed = np.einsum("i,ijk->jk", probabilities, motion)
        output.update(mixture_covariance_rad2=mixed.tolist(),
                      mixture_rms_rad=np.sqrt(mixed.diagonal()).tolist())
    return output


def _paired(a, b, weights, target, limit, tie, unit):
    """Compare outcomes at identical draws, with separate signed and target-based metrics."""
    delta = b-a
    da, db = np.abs(a-target), np.abs(b-target)
    gain = da-db
    matrix = np.column_stack((a,b,delta,gain))
    centered = matrix-matrix[0]
    shift = weights @ centered
    covariance = ((centered-shift).T*weights) @ (centered-shift)
    def probability(mask):
        return float(weights[mask].sum())

    return dict(unit=unit, target=target, limit=limit, tie=tie,
                difference=delta.tolist(), improvement=gain.tolist(),
                mean_difference=float(delta[0]+shift[2]), std_difference=float(np.sqrt(covariance[2,2])),
                mean_improvement=float(gain[0]+shift[3]), std_improvement=float(np.sqrt(covariance[3,3])),
                covariance_ab=float(covariance[0,1]), better=probability(gain>tie),
                worse=probability(gain < -tie), tied=probability(abs(gain)<=tie),
                exceed_a=probability(da>limit), exceed_b=probability(db>limit),
                newly_exceeds=probability((db>limit) & (da<=limit)),
                recovered=probability((da>limit) & (db<=limit)))


def calibrate_labels(signals, controls):
    """Fit conditional error rates from independently verified enabled controls."""
    from scipy.stats import beta, betabinom

    if not isinstance(controls, dict) or not controls or not isinstance(signals, dict):
        raise ValueError("provide signals and independent label controls")
    fitted = deepcopy(signals)
    audit = {}
    for channel, settings in controls.items():
        if (channel not in fitted or not isinstance(settings, dict)
                or set(settings) != {"source", "coverage", "false_positive", "false_negative"}
                or not isinstance(settings["source"], str) or not settings["source"].strip()):
            raise ValueError("give source, coverage and both error controls per known signal")
        coverage = _number(settings["coverage"])
        if not 0 < coverage < 1:
            raise ValueError("choose coverage within (0,1)")
        row = audit[channel] = dict(source=settings["source"], coverage=coverage)
        for name in ("false_positive", "false_negative"):
            if name in fitted[channel]:
                raise ValueError("remove fixed rates before fitting error controls")
            spec = settings[name]
            if (not isinstance(spec, dict) or set(spec)-{"holdout"} != {"prior", "train"}
                    or not isinstance(spec["prior"], list) or len(spec["prior"]) != 2):
                raise ValueError("provide beta prior [error, correct], train and optional holdout")
            a, b = map(_number, spec["prior"])
            if min(a,b) <= 0:
                raise ValueError("require positive beta shapes")

            def counts(key):
                values = spec[key]
                if (not isinstance(values, list) or len(values) != 2
                        or any(type(i) is not int or i < 0 for i in values) or sum(values) == 0):
                    raise ValueError("use nonempty counts [errors, correct]")
                return values

            errors, correct = counts("train")
            a += errors
            b += correct
            p = fitted[channel][name] = a/(a+b)
            result = row[name] = dict(prior=spec["prior"], train=spec["train"], posterior=[a,b],
                                      mean=p, interval=list(map(float, beta.interval(coverage, a, b))))
            if "holdout" in spec:
                bad, good = counts("holdout")
                n = bad+good
                distribution = betabinom(n, a, b)
                low, high = map(int, distribution.interval(coverage))
                result["holdout"] = dict(counts=spec["holdout"], error_interval=[low,high],
                                         covered=low <= bad <= high,
                                         log_probability=float(distribution.logpmf(bad)),
                                         brier=(bad*(1-p)**2+good*p**2)/n)
    return dict(signals=fitted, calibration=audit)


def signal_deadline(job, channel, cycles, consecutive, *, label="detected", holdout=None, future_truth=None):
    """Forecast a fresh run of consecutive reports, scoring optional withheld cycles."""
    from ._signal_history import first_run
    if (type(cycles) is not int or type(consecutive) is not int or not 1 <= consecutive <= cycles
            or channel not in job.get("signals", {}) or label not in ("detected", "lost")
            or job.get("gate_persistence") is None):
        raise ValueError("give gate_persistence, signal, label and positive run within cycles")
    if holdout is not None and (not isinstance(holdout, list) or len(holdout) != cycles
                                or any(item not in ("lost", "detected") for item in holdout)):
        raise ValueError("holdout needs one independent report per future cycle")
    _validate_truth(job, future_truth, cycles)
    report = solve(**job)
    result = first_run(report, job, channel, cycles, consecutive, label, future_truth)
    if future_truth is not None:
        result["future_truth"] = future_truth
    _score_run(result, holdout, label, consecutive)
    return result


def _validate_truth(job, future_truth, cycles):
    if future_truth is not None and (
            not isinstance(future_truth, list) or len(future_truth) != len(job["samples"])
            or any(not isinstance(path, list) or len(path) != cycles
                   or any(type(flag) is not bool for flag in path) for path in future_truth)):
        raise ValueError("future_truth needs one boolean per draw and future cycle")


def _score_run(result, holdout, label, consecutive):
    if holdout is not None:
        run = 0
        observed = None
        for i, item in enumerate(holdout):
            run = run+1 if item == label else 0
            if run == consecutive:
                observed = i+1
                break
        result["holdout"] = dict(first_cycle=observed,
                                 brier=(result["by_deadline"]-int(observed is not None))**2)


def calibrate_gate(*, source, train, holdout=None):
    """Conditional MLE from independent, directly observed gate state sequences."""
    if not isinstance(source, str) or not source.strip():
        raise ValueError("describe independent gate control source")

    def counts(traces):
        table = [[0, 0], [0, 0]]
        if not isinstance(traces, list) or not traces:
            raise ValueError("give independent gate sequences")
        for path in traces:
            if (not isinstance(path, list) or len(path) < 2
                    or any(type(x) is not bool for x in path)):
                raise ValueError("each gate sequence needs at least two boolean states")
            for x, y in zip(path, path[1:]):
                table[int(x)][int(y)] += 1
        return table

    matrix = counts(train)
    off, on = matrix
    if not sum(off) or not sum(on) or not off[1]+on[0]:
        raise ValueError("observe transitions from both states and at least one switch")
    up, down = off[1]/sum(off), on[0]/sum(on)
    persistence = max(0., 1-(up+down))
    # Negative association lies outside the retain-or-redraw family.
    # On its independence boundary both rows share the pooled success rate.
    enable = up/(up+down) if persistence else (off[1]+on[1])/(sum(off)+sum(on))
    probabilities = [(1-persistence)*enable, 1-(1-persistence)*(1-enable)]

    def score(table):
        total = sum(map(sum, table))
        loss = surprise = 0.
        impossible = 0
        for row, prob in zip(table, probabilities):
            for n, p in zip(row, (1-prob, prob)):
                loss += n*(1-p)**2
                if p:
                    surprise -= n*math.log(p)
                else:
                    impossible += n
        return dict(transitions=table, count=total, brier=loss/total,
                    log_probability=None if impossible else -surprise, impossible=impossible)

    result = dict(source=source, enable_probability=enable, persistence=persistence,
                  next_on=probabilities, train=score(matrix))
    if holdout is not None:
        result["holdout"] = score(counts(holdout))
    return result


def gate_deadline(job, channel, cycles, consecutive, *, source, train, candidates,
                  label="detected", future_truth=None, holdout=None):
    """Average first-run forecasts over a discrete prior on a shared gate."""
    return _forecast({}, job, channel, cycles, consecutive, source=source, train=train,
                     candidates=candidates, label=label, future_truth=future_truth, holdout=holdout)


def _forecast(cache, /, job, channel, cycles, consecutive, *, source, train, candidates,
                  label="detected", future_truth=None, holdout=None):
    """Average first-run forecasts over a discrete prior on a shared gate."""
    from scipy.special import logsumexp
    from ._signal_history import first_run

    gate = job["signals"][channel].get("gate")
    if gate is None or not isinstance(candidates, list) or not candidates:
        raise ValueError("select a gated channel and give a discrete gate prior")
    if (type(cycles) is not int or type(consecutive) is not int or not 1 <= consecutive <= cycles
            or label not in ("detected", "lost")):
        raise ValueError("give a positive run length within cycles and a label")
    _validate_truth(job, future_truth, cycles)
    fit = calibrate_gate(source=source, train=train)
    counts = fit["train"]["transitions"]
    rows, scores = [], []
    for candidate in candidates:
        if set(candidate) != {"probability", "enable_probability", "persistence"}:
            raise ValueError("give probability, enable_probability and persistence")
        prior, enable, rho = (_number(candidate[k]) for k in
                              ("probability", "enable_probability", "persistence"))
        if not 0 < prior <= 1 or not 0 < enable < 1 or not 0 <= rho < 1:
            raise ValueError("use positive prior mass, interior enable and persistence in [0,1)")
        up, down = (1-rho)*enable, (1-rho)*(1-enable)
        control = (counts[0][1]*math.log(up)+counts[0][0]*math.log1p(-up)
                   + counts[1][0]*math.log(down)+counts[1][1]*math.log1p(-down))
        scenario = deepcopy(job)
        for spec in scenario["signals"].values():
            if spec.get("gate", {}).get("name") == gate["name"]:
                spec["gate"]["enable_probability"] = enable
        scenario.setdefault("gate_persistence", {})[gate["name"]] = rho
        report = _evaluate(cache, **scenario)
        joint = report["selection"]["conditioning"]["log_joint_kernel"]
        forecast = first_run(report, scenario, channel, cycles, consecutive, label, future_truth)
        scores.append(math.log(prior)+control+joint)
        rows.append(dict(candidate, control_log_probability=control,
                         log_joint_kernel=joint, forecast=forecast))
    if not math.isclose(math.fsum(r["probability"] for r in rows), 1., rel_tol=1e-12):
        raise ValueError("gate prior masses must sum to one")
    weights = np.exp(np.array(scores)-logsumexp(scores))
    weights /= weights.sum()
    for row, weight in zip(rows, weights):
        row["posterior"] = float(weight)
    first = weights @ np.array([r["forecast"]["first_probability"] for r in rows])
    mean = math.fsum(first)
    spread = math.fsum(r["posterior"]*(r["forecast"]["by_deadline"]-mean)**2 for r in rows)
    result = dict(gate=gate["name"], calibration=fit, candidates=rows,
                  first_probability=first.tolist(), by_deadline=mean,
                  no_run_probability=math.fsum(r["posterior"]*r["forecast"]["no_run_probability"]
                                               for r in rows), between_gate_std=math.sqrt(spread))
    if holdout is not None:
        if (not isinstance(holdout, list) or len(holdout) != cycles
                or any(item not in ("lost", "detected") for item in holdout)):
            raise ValueError("holdout needs one independent report per future cycle")
    _score_run(result, holdout, label, consecutive)
    return result


def paired_gate_deadline(job, channel, consecutive, *, history_paths, future_paths,
                         holdouts=None, **gate):
    """Use measured baseline history to forecast two designs on the same draws."""
    if ("history_truth" in job or not isinstance(history_paths, dict)
            or not history_paths or not history_paths.keys() <= job["signals"].keys()
            or not isinstance(future_paths, list) or not future_paths
            or any(not isinstance(paths, list) or len(paths) != len(job["signal_rounds"])
                   for paths in history_paths.values())):
        raise ValueError("align history_paths with signal rounds and give future_paths")
    if holdouts is None:
        holdouts = {}
    if not isinstance(holdouts, dict) or set(holdouts)-{"baseline", "alternative"}:
        raise ValueError("give separate baseline and alternative holdouts")
    baseline = deepcopy(job)
    alternative = baseline.pop("comparison")["model"]

    cache = {"capture": job["signals"]}

    def truth(model, paths, *, save=False):
        # Only collect physical detection, with no conditioning or signal errors.
        specs = {}
        for key, sequence in paths.items():
            spec = job["signals"][key]
            for path in sequence:
                specs[path] = dict(value=spec["value"], unit=spec["unit"])
        report = _evaluate(cache if save else None, source=job["source"],
                       model=model, analysis=job.get("analysis"),
                       contact_events=job.get("contact_events") if save else None,
                       parameters=job["parameters"], samples=job["samples"],
                       readings=job["readings"], signals=specs)
        return [{key: [row[path]["detected"] for path in sequence]
                 for key, sequence in paths.items()} for row in report["signals"]["samples"]]

    combined = deepcopy(history_paths)
    combined.setdefault(channel, []).extend(future_paths)
    rows = truth(baseline["model"], combined, save=True)
    future = [row[channel][-len(future_paths):] for row in rows]
    baseline["history_truth"] = [{key: row[key][:len(paths)] for key, paths in history_paths.items()}
                                 for row in rows]
    other = [row[channel] for row in truth(alternative, {channel: future_paths})]
    result = dict(history_truth=baseline["history_truth"], future_truth=future,
                  alternative_truth=other)
    for name, sequence in (("baseline", future), ("alternative", other)):
        result[name] = _forecast(cache, baseline, channel, len(future_paths), consecutive,
                                     future_truth=sequence, holdout=holdouts.get(name), **gate)
    result["delta_by_deadline"] = result["alternative"]["by_deadline"]-result["baseline"]["by_deadline"]
    return result
