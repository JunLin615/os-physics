"""Compare a common stop clearance with bounded displacement readings."""
import math

from . import solid


def _limits(pair):
    if (not isinstance(pair, (list, tuple)) or len(pair) != 2
            or any(type(x) not in (int, float) or not math.isfinite(x) for x in pair)
            or pair[0] > pair[1]):
        raise ValueError("finite ordered pair required")
    return pair


def _trial(model, index, observations, lo, hi, stiffness=None):
    center = lo+.5*(hi-lo)
    if hi-center > center:
        center = math.nextafter(center, hi)
    stops = list(model["stops"])
    stops[index] = dict(stops[index], gap_m=center)
    if stiffness is not None:
        a, b = stiffness
        k = a+.5*(b-a)
        relative = max(k-a, b-k)/k
        if relative >= 1.:
            return dict(unresolved="stiffness range too wide for relative bounds")
        errors = [0.]*len(stops)
        errors[index] = relative
        model = dict(model, stop_stiffness_relative_errors=errors)
        stops[index]["stiffness_N_m3"] = k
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


def _jobs(experiments):
    if not isinstance(experiments, dict) or not experiments:
        raise ValueError("named experiments required")
    jobs = {}
    for name, spec in experiments.items():
        if (not isinstance(name, str) or not name or not isinstance(spec, dict)
                or set(spec) != {"structure", "stop", "observed_m"}):
            raise ValueError("name each experiment and specify structure, stop and observed_m")
        model, index, observations = spec["structure"], spec["stop"], spec["observed_m"]
        if (not isinstance(model, dict) or "stop_gap_errors_m" in model
                or "stop_stiffness_relative_errors" in model or type(index) is not int
                or not 0 <= index < len(model.get("stops", ())) or "gap_m" not in model["stops"][index]):
            raise ValueError("choose one unilateral stop per structure without other gap errors")
        if (not isinstance(observations, dict) or not observations
                or not observations.keys() <= model.get("stop_observations", {}).keys()):
            raise ValueError("observed_m must select named stop observations")
        for pair in observations.values():
            _limits(pair)
        jobs[name] = model, index, observations

    return jobs


def solve(source, gap_m, experiments, depth, stiffness_N_m3=None, zero_m=None, holdouts=None):
    """Bound shared clearance, optional stiffness and a common additive reading zero."""
    lo, hi = _limits(gap_m)
    if lo < 0. or type(depth) is not int or depth < 0:
        raise ValueError("nonnegative gap and nonnegative integer depth required")
    if not isinstance(source, str) or not source.strip():
        raise ValueError("source and named experiments required")
    jobs = _jobs(experiments)
    if any(arg is not None for arg in (stiffness_N_m3, zero_m, holdouts)):
        stiffness = None if stiffness_N_m3 is None else _limits(stiffness_N_m3)
        if stiffness is not None and stiffness[0] <= 0:
            raise ValueError("positive stiffness required")
        zero = [0., 0.] if zero_m is None else _limits(zero_m)
        withheld = {} if holdouts is None else _jobs(holdouts)
        if jobs.keys() & withheld.keys():
            raise ValueError("distinct training and holdout names required")
        return _joint(source, jobs, withheld, depth, [lo, hi], stiffness, zero)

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


def _window(results, jobs, zero):
    """Project a common additive zero out of simultaneous interval comparisons."""
    a, b = c, d = zero
    complete = True
    for name, job in jobs.items():
        result = results[name]
        if "readings" not in result:
            complete = False
            continue
        for key, (lo, hi) in job[2].items():
            reading = result["readings"][key]
            left, right = reading["interval_m"]
            # Replace comparisons against the unshifted observation by the
            # common-zero comparison below.
            reading.pop("inside")
            reading.pop("excluded")
            a, b = max(a, lo-right), min(b, hi-left)
            c, d = max(c, lo-left), min(d, hi-right)
    if a > b:
        return dict(status="excluded", possible_zero_m=None, inside_zero_m=None)
    inside = [c, d] if complete and c <= d else None
    return dict(status="inside" if inside else "unresolved", possible_zero_m=[a, b],
                inside_zero_m=inside)


def _projection(rows, key):
    values = sorted(row[key] for row in rows if row["status"] != "excluded" and row[key] is not None)
    out = []
    for a, b in values:
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def _children(gap, stiffness, level):
    # Alternate nondegenerate coordinates, never bisect the zero.
    for axis in (level % 2, 1-level % 2):
        box = [gap, stiffness]
        if box[axis] is None:
            continue
        lo, hi = box[axis]
        mid = lo+.5*(hi-lo)
        if lo < mid < hi:
            for interval in ([mid, hi], [lo, mid]):
                box[axis] = interval
                yield (*box, level+1)
            return


def _joint(source, jobs, withheld, depth, gap, stiffness, zero):
    stack = [(gap, stiffness, 0)]
    rows = []
    solves = 0
    checks = []
    while stack:
        gap, stiffness, level = stack.pop()
        results = {name: _trial(*job, *gap, stiffness) for name, job in jobs.items()}
        solves += len(jobs)
        row = _window(results, jobs, zero)
        if row["status"] == "unresolved" and level < depth:
            children = list(_children(gap, stiffness, level))
            if children:
                stack.extend(children)
                continue
        rows.append(dict(row, gap_m=gap, stiffness_N_m3=stiffness, experiments=results))
        if withheld and row["status"] != "excluded":
            held = {name: _trial(*job, *gap, stiffness) for name, job in withheld.items()}
            solves += len(held)
            # An outer zero interval suffices for exclusion. For guaranteed
            # agreement require the same zero to fit *all* training readings.
            joint = _window(held, withheld, row["possible_zero_m"])
            inner = row["inside_zero_m"]
            if joint["inside_zero_m"]:
                a, b = joint["inside_zero_m"]
                if inner and max(a, inner[0]) <= min(b, inner[1]):
                    joint["inside_zero_m"] = [max(a, inner[0]), min(b, inner[1])]
                else:
                    joint.update(status="unresolved", inside_zero_m=None)
            for result in held.values():
                for reading in result.get("readings", {}).values():
                    reading["predicted_m"] = [x+y for x, y in zip(reading["interval_m"], row["possible_zero_m"])]
            checks.append(dict(joint, box=len(rows)-1, experiments=held))
    return dict(source=source, solves=solves, boxes=rows, holdouts=checks,
                possible_m=_projection(rows, "gap_m"),
                possible_stiffness_N_m3=_projection(rows, "stiffness_N_m3"),
                possible_zero_m=_projection(rows, "possible_zero_m"))
