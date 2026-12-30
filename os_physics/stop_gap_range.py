"""Compare a common stop clearance with bounded displacement readings."""
import math

from . import solid


def _limits(pair):
    if (not isinstance(pair, (list, tuple)) or len(pair) != 2
            or any(type(x) not in (int, float) or not math.isfinite(x) for x in pair)
            or pair[0] > pair[1]):
        raise ValueError("finite ordered pair required")
    return pair


def _trial(model, index, observations, lo, hi):
    center = lo+.5*(hi-lo)
    if hi-center > center:
        center = math.nextafter(center, hi)
    stops = list(model["stops"])
    stops[index] = dict(stops[index], gap_m=center)
    errors = [0.]*len(stops)
    errors[index] = max(center-lo, hi-center)
    try:
        data = solid.solve(**dict(model, stops=stops, stop_gap_errors_m=errors))["stop_shift"]
    except ValueError as exc:
        if "stop equilibrium did not converge" not in str(exc) and "line search failed" not in str(exc):
            raise
        return dict(unresolved=str(exc))
    except (ArithmeticError, RuntimeError) as exc:
        return dict(unresolved=str(exc))
    records = [data]
    for key in ("local", "shared"):
        if key in data and "readings" in data[key]:
            records.append(data[key])
    predictions = {}
    for name, limits in observations.items():
        pairs = [result["readings"][name][field] for result in records
                 for field in ("interval_m", "secant_m")]
        if not all(math.isfinite(v) for pair in pairs for v in pair):
            return dict(unresolved="nonfinite response bound")
        lower = max(pair[0] for pair in pairs)
        upper = min(pair[1] for pair in pairs)
        if lower > upper:
            return dict(unresolved="inconsistent response bounds")
        inside = limits[0] <= lower and upper <= limits[1]
        excluded = upper < limits[0] or lower > limits[1]
        predictions[name] = dict(interval_m=[lower, upper], inside=inside, excluded=excluded)
    return dict(center_m=center, readings=predictions)


def _union(rows, states):
    result = []
    for row in rows:
        if row["status"] not in states:
            continue
        lo, hi = row["gap_m"]
        if result and lo == result[-1][1]:
            result[-1][1] = hi
        else:
            result.append([lo, hi])
    return result


def solve(source, gap_m, experiments, depth):
    """Classify whole clearance intervals with all other model inputs fixed."""
    lo, hi = _limits(gap_m)
    if lo < 0. or type(depth) is not int or depth < 0:
        raise ValueError("nonnegative gap and nonnegative integer depth required")
    if not isinstance(source, str) or not source.strip() or not isinstance(experiments, dict) or not experiments:
        raise ValueError("source and named experiments required")
    jobs = {}
    for name, spec in experiments.items():
        if (not isinstance(name, str) or not name or not isinstance(spec, dict)
                or set(spec) != {"structure", "stop", "observed_m"}):
            raise ValueError("name each experiment and specify structure, stop and observed_m")
        model, index, observations = spec["structure"], spec["stop"], spec["observed_m"]
        if (not isinstance(model, dict) or "stop_gap_errors_m" in model or type(index) is not int
                or not 0 <= index < len(model.get("stops", ())) or "gap_m" not in model["stops"][index]):
            raise ValueError("choose one unilateral stop per structure without other gap errors")
        if (not isinstance(observations, dict) or not observations
                or not observations.keys() <= model.get("stop_observations", {}).keys()):
            raise ValueError("observed_m must select named stop observations")
        for pair in observations.values():
            _limits(pair)
        jobs[name] = model, index, observations

    stack = [(lo, hi, 0)]
    rows = []
    solves = 0
    while stack:
        a, b, level = stack.pop()
        results = {name: _trial(*job, a, b) for name, job in jobs.items()}
        solves += len(jobs)
        readings = [r for result in results.values() for r in result.get("readings", {}).values()]
        if any(r["excluded"] for r in readings):
            state = "excluded"
        elif all("readings" in r for r in results.values()) and all(r["inside"] for r in readings):
            state = "inside"
        else:
            mid = a+.5*(b-a)
            if level < depth and a < mid < b:
                stack.extend(((mid, b, level+1), (a, mid, level+1)))
                continue
            state = "unresolved"
        rows.append(dict(gap_m=[a, b], status=state, experiments=results))
    return dict(source=source, solves=solves, inside_m=_union(rows, {"inside"}),
                possible_m=_union(rows, {"inside", "unresolved"}), intervals=rows)
