"""Ideal Type T junction pair and converter reference on ITS-90."""
import math

from scipy.optimize import brentq


# NIST Monograph 175, Table 9.3.1, ascending powers of °C, output µV.
_NEG = (0., 38.748106364, .044194434347, .00011844323105, 2.0032973554e-5,
        9.0138019559e-7, 2.2651156593e-8, 3.6071154205e-10, 3.8493939883e-12,
        2.8213521925e-14, 1.4251594779e-16, 4.8768662286e-19, 1.079553927e-21,
        1.3945027062e-24, 7.9795153927e-28)
_POS = (0., 38.748106364, .033292227880, .00020618243404, -2.1882256846e-6,
        1.0996880928e-8, -3.0815758772e-11, 4.5479135290e-14, -2.7512901673e-17)


def _finite(value):
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError("expected a finite number")


def emf(t):
    """Reference microvolts relative to 0 °C, restricted to −200 through 400 °C."""
    _finite(t)
    if not -200 <= t <= 400:
        raise ValueError("Type T model requires -200 to 400 deg C")
    result = 0.
    for coefficient in reversed(_NEG if t < 0 else _POS):
        result = result*t+coefficient
    return result


def temperature(voltage):
    """Invert the reference curve in µV without extrapolation."""
    _finite(voltage)
    if not emf(-200.) <= voltage <= emf(400.):
        raise ValueError("voltage outside supported Type T reference range")
    if voltage == 0:
        return 0.
    return brentq(lambda t: emf(t)-voltage, -200., 400.)


def _bounds(pair, name):
    if not isinstance(pair, list) or len(pair) != 2:
        raise ValueError(f"expected [low, high] for {name}")
    for t in pair:
        emf(t)
    if pair[0] > pair[1]:
        raise ValueError(f"reversed {name} interval")
    return pair


def _contrast(reference, compensation, pair):
    """Exact endpoint reduction for two indication intervals sharing one terminal."""
    _bounds(reference, "reference_C")
    if not isinstance(pair, list) or len(pair) != 2:
        raise ValueError("supply two indicated intervals")
    first, second = [_bounds(item, "indicated_C") for item in pair]
    rows = []
    for terminal in reference:
        def rises(bounds):
            return [solve(terminal, compensation, indicated_C=z)["rise_K"] for z in bounds]
        a, b = rises(first), rises(second)
        rows.append(dict(reference_C=terminal, first_K=a, second_K=b,
                         difference_K=[b[0]-a[1], b[1]-a[0]]))
    # d hot / d terminal = E'(terminal)/E'(hot). For fixed indications
    # their difference therefore moves monotonically toward zero.
    def union(key):
        return [min(r[key][0] for r in rows), max(r[key][1] for r in rows)]
    a, b = union("first_K"), union("second_K")
    return dict(endpoints=rows, compensation_C=compensation, first_K=a, second_K=b,
                shared_difference_K=union("difference_K"),
                separate_difference_K=[b[0]-a[1], b[1]-a[0]])


def solve(reference_C, compensation_C, *, hot_C=None, wire_uV=None, indicated_C=None,
          indication_pair_C=None):
    """Specify one hot junction, raw differential EMF or compensated indication."""
    if indication_pair_C is not None:
        if any(x is not None for x in (hot_C, wire_uV, indicated_C)):
            raise ValueError("give indication_pair_C separately from single readings")
        return _contrast(reference_C, compensation_C, indication_pair_C)
    if sum(x is not None for x in (hot_C, wire_uV, indicated_C)) != 1:
        raise ValueError("supply exactly one of hot_C, wire_uV or indicated_C")
    cold, offset = emf(reference_C), emf(compensation_C)
    if hot_C is not None:
        wire_uV = emf(hot_C)-cold
    elif indicated_C is not None:
        wire_uV = emf(indicated_C)-offset
    else:
        _finite(wire_uV)
    if hot_C is None:
        hot_C = (indicated_C if cold == offset and indicated_C is not None
                 else temperature(wire_uV+cold))
    if indicated_C is None:
        indicated_C = hot_C if cold == offset else temperature(wire_uV+offset)
    return dict(reference_C=reference_C, compensation_C=compensation_C,
                wire_uV=wire_uV, hot_C=hot_C, indicated_C=indicated_C,
                rise_K=hot_C-reference_C, indication_error_K=indicated_C-hot_C)
