"""Map bracketing Type T windows to simultaneous convex axial travel bounds."""
import math

from .axial_profile import solve as profile
from .type_t import solve as junction, _finite, _bounds


def _response(guard, width, lag, weights):
    """Minimum average of a delayed first-order step on uniform aperture knots."""
    if weights is None:
        return -math.expm1(-guard/lag) if lag else 1.
    if not isinstance(weights, list) or len(weights) < 2:
        raise ValueError("give at least two late aperture weights")
    for x in weights:
        _finite(x)
    if min(weights) < 0 or max(weights) == 0:
        raise ValueError("nonnegative late weights with positive integral required")
    if not lag:
        return 1.
    step = width/(len(weights)-1)
    z = step/lag
    # Mean of 1-exp(-z*u) under densities 2(1-u) and 2u.
    if z < .25:
        def response(right):
            total = 0.
            term = 1.
            for k in range(1, 15):
                term *= -z/k
                total -= 2*term/(k+2)/(1 if right else k+1)
            return total
        left, right = response(False), response(True)
    else:
        inv = 1/z
        mass = -math.expm1(-z)*inv
        moment = (mass-math.exp(-z))*inv
        left, right = 1-2*(mass-moment), 1-2*moment
    peak = max(weights)
    scale = [w/peak for w in weights]
    pieces = []
    for i, (a, b) in enumerate(zip(scale, scale[1:])):
        age = (guard+i*step)/lag
        pieces.append(-(a+b)*math.expm1(-age)+math.exp(-age)*(a*left+b*right))
    return math.fsum(pieces)/math.fsum(a+b for a, b in zip(scale, scale[1:]))


def solve(*, source, probes, time_s, initial_K, alpha_per_K, gap_m,
          compensation_C, error_K=0., terminal_error_K=0., lag_max_s=0., clock_error_s=0.,
          shared_terminal_panels=None, terminal_drift_K_s=0.):
    """Assume monotone heating, matched initial junctions and nonnegative apertures."""
    for value in (time_s, initial_K, error_K, terminal_error_K, lag_max_s, clock_error_s):
        _finite(value)
    if min(error_K, terminal_error_K, lag_max_s, clock_error_s) < 0 or time_s <= 0:
        raise ValueError("positive target time and nonnegative error and lag bounds required")
    if not isinstance(probes, list) or len(probes) < 2:
        raise ValueError("need at least two probes including both ends")
    if not isinstance(source, str) or not source.strip():
        raise ValueError("describe the measurements and shape assumption")
    for number in (alpha_per_K, gap_m):
        _finite(number)
    if min(initial_K, alpha_per_K) <= 0 or gap_m < 0:
        raise ValueError("check initial temperature, expansion and gap")
    _finite(terminal_drift_K_s)
    if shared_terminal_panels is None:
        if terminal_drift_K_s:
            raise ValueError("terminal drift requires shared terminal panels")
        return _panel(source, probes, time_s, initial_K, alpha_per_K, gap_m, compensation_C,
                      error_K, terminal_error_K, lag_max_s, clock_error_s,
                      [-terminal_error_K, terminal_error_K], 0.)
    n = shared_terminal_panels
    if type(n) is not int or n < 1 or terminal_drift_K_s < 0:
        raise ValueError("positive integer panel count and nonnegative drift required")
    edges = [terminal_error_K*((2*i-n)/n) for i in range(n+1)]
    kept = []
    for a, b in zip(edges, edges[1:]):
        row = _panel(source, probes, time_s, initial_K, alpha_per_K, gap_m, compensation_C,
                     error_K, terminal_error_K, lag_max_s, clock_error_s,
                     [a, b], terminal_drift_K_s)
        if row["compatible"]:
            kept.append(dict(row, target_bias_K=[a, b]))
    result = dict(source=source, time_s=time_s, compatible=bool(kept), panels=kept)
    if kept:
        for field in ("mean_K", "free_travel_m", "free_overlap_m"):
            result[field] = [min(r[field][0] for r in kept), max(r[field][1] for r in kept)]
        status = {r["clearance_comparison"] for r in kept}
        result["clearance_comparison"] = status.pop() if len(status) == 1 else "unresolved"
    return result


def _panel(source, probes, time_s, initial_K, alpha_per_K, gap_m, compensation_C,
           error_K, terminal_error_K, lag_max_s, clock_error_s, bias, drift):
    positions, temperatures, attenuation = [], [], []
    for i, probe in enumerate(probes):
        if (not isinstance(probe, dict) or "position_m" not in probe
                or not isinstance(probe.get("windows"), list) or len(probe["windows"]) != 2):
            raise ValueError("give one early and one late window per position")
        position = probe["position_m"]
        _finite(position)
        if (not i and position != 0) or (i and position <= positions[-1]):
            raise ValueError("positions must increase from zero")
        positions.append(position)
        corners = []
        for j, window in enumerate(probe["windows"]):
            if (not isinstance(window, dict) or not isinstance(window.get("interval_s"), list)
                    or len(window["interval_s"]) != 2):
                raise ValueError("expected a time interval per window")
            start, end = window["interval_s"]
            _finite(start)
            _finite(end)
            if not clock_error_s <= start < end:
                raise ValueError("require ordered window support after initialization")
            sign = 2*j-1
            guard = (start-time_s if j else time_s-end)-clock_error_s
            if guard < 0:
                raise ValueError("windows must bracket the target under clock uncertainty")
            terminal = _bounds(window.get("terminal_C"), "terminal_C")
            code = window.get("indicated_C")
            _finite(code)
            distance = max(abs(start-time_s), abs(end-time_s))+clock_error_s
            allowance = min(terminal_error_K, sign*bias[j]+drift*distance)
            hot = junction(terminal[j]+sign*allowance, compensation_C,
                           indicated_C=code+sign*error_K)["hot_C"]+273.15
            if j:
                retained = _response(guard, end-start, lag_max_s, probe.get("late_weights"))
                if retained == 0:
                    raise ValueError("need positive late guard or known aperture for nonzero lag")
                attenuation.append(retained)
                hot = initial_K+(hot-initial_K)/retained
            corners.append(hot)
        corners[0] = max(initial_K, corners[0])
        temperatures.append(corners)
    for i, (lower, upper) in enumerate(temperatures):
        if upper < lower:
            return dict(source=source, compatible=False, conflict_index=i)
    result = profile(source=source, position_m=positions, temperature_K=temperatures,
                     initial_K=initial_K, alpha_per_K=alpha_per_K, gap_m=gap_m)
    return dict(result, time_s=time_s, temperature_K=temperatures, minimum_response=attenuation)
