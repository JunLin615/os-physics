"""Map bracketing Type T windows to simultaneous convex axial travel bounds."""
import math

from .axial_profile import solve as profile
from .type_t import solve as junction, _finite, _bounds


def solve(*, source, probes, time_s, initial_K, alpha_per_K, gap_m,
          compensation_C, error_K=0., terminal_error_K=0., lag_max_s=0., clock_error_s=0.):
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
            hot = junction(terminal[j]+sign*terminal_error_K, compensation_C,
                           indicated_C=code+sign*error_K)["hot_C"]+273.15
            if j:
                retained = -math.expm1(-guard/lag_max_s) if lag_max_s else 1.
                if retained == 0:
                    raise ValueError("positive late guard required with uncertain nonzero lag")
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
