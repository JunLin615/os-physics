"""Bound Type T hot junction temperatures under one shared voltage calibration."""

from fractions import Fraction as F

from .type_t import _finite, _bounds, emf, temperature
from ._halfplane import clip


def _interval(pair):
    if not isinstance(pair, list) or len(pair) != 2:
        raise ValueError("give a closed two-number interval")
    for x in pair:
        _finite(x)
    if pair[0] > pair[1]:
        raise ValueError("reversed interval")
    return tuple(map(F, pair))


def _voltage(bounds):
    return tuple(F(emf(t)) for t in _bounds(bounds, "temperature"))


def _standards(rows):
    if not isinstance(rows, dict):
        raise ValueError("name each standard")
    for name, row in rows.items():
        if (
            not isinstance(name, str)
            or not name.strip()
            or not isinstance(row, dict)
            or row.keys() != {"hot_C", "reading_uV"}
        ):
            raise ValueError("give hot_C and reading_uV for each named standard")
        yield name, _voltage(row["hot_C"]), _interval(row["reading_uV"])


def _apply(poly, hot, reading):
    # Reading range [g E_low+c,g E_high+c] must overlap the observed range.
    if poly:
        poly = clip(poly, -reading[0], hot[1], 1)
    if poly:
        poly = clip(poly, reading[1], -hot[0], -1)
    return poly


def _hot(poly, signal):
    low = min((signal[0] - c) / g for g, c in poly)
    high = max((signal[1] - c) / g for g, c in poly)
    bounds = [float(low), float(high)]
    if low < emf(-200.0) or high > emf(400.0):
        return dict(hot_emf_uV=bounds, hot_C=None)
    return dict(hot_emf_uV=bounds, hot_C=list(map(temperature, bounds)))


def _fit(ref, g0, g1, b0, b1, train):
    # Eliminate terminal and offset into c=b-g E(reference).
    poly = [
        (g0, b0 - g0 * ref[1]),
        (g1, b0 - g1 * ref[1]),
        (g1, b1 - g1 * ref[0]),
        (g0, b1 - g0 * ref[0]),
    ]
    for name, hot, signal in train:
        poly = _apply(poly, hot, signal)
        if not poly:
            return [], name
    poly = list(dict.fromkeys(poly))
    lo = max(ref[0], min((b0 - c) / g for g, c in poly))
    hi = min(ref[1], max((b1 - c) / g for g, c in poly))
    return poly, (lo, hi)


def solve(
    *, source, reference_C, gain, offset_uV, standards, holdouts=None, queries_uV=None,
    terminal_history=None, diagnose=False
):
    """Positive gain and fixed offset with a fixed or rate-limited terminal."""
    if not isinstance(source, str) or not source.strip() or not standards:
        raise ValueError(
            "describe the evidence and provide at least one calibration standard"
        )
    ref = _voltage(reference_C)
    g0, g1 = _interval(gain)
    b0, b1 = _interval(offset_uV)
    if g0 <= 0:
        raise ValueError("positive gain required")
    train = list(_standards(standards))
    checks = list(_standards({} if holdouts is None else holdouts))
    if any(k in standards for k, _, _ in checks):
        raise ValueError("use distinct calibration and holdout names")
    queries = {} if queries_uV is None else queries_uV
    if not isinstance(queries, dict) or any(
        not isinstance(k, str) or not k.strip() for k in queries
    ):
        raise ValueError("name each query")
    queries = {k: _interval(v) for k, v in queries.items()}
    if type(diagnose) is not bool or (diagnose and terminal_history is not None):
        raise ValueError("diagnose is a boolean for fixed-terminal calibrations")
    if terminal_history is not None:
        from ._type_t_drift import fit
        return fit(source, ref, (g0, g1), (b0, b1), train, checks, queries, terminal_history)
    extra = {}
    if diagnose:
        from ._type_t_residual import diagnose as residual
        extra["residual"] = residual(ref,(g0,g1),(b0,b1),train)
    poly, bounds = _fit(ref, g0, g1, b0, b1, train)
    if not poly:
        return dict(source=source, feasible=False, first_inconsistent=bounds, **extra)
    lo, hi = bounds
    vertices = []
    for g, c in poly:
        r = max(ref[0], (b0 - c) / g)
        vertices.append(
            dict(
                gain=float(g),
                intercept_uV=float(c),
                reference_C=temperature(float(r)),
                offset_uV=float(c + g * r),
            )
        )
    joint = poly
    held = {}
    for k, hot, signal in checks:
        held[k] = dict(
            compatible=bool(_apply(poly, hot, signal)),
            predicted_uV=[
                float(min(g * hot[0] + c for g, c in poly)),
                float(max(g * hot[1] + c for g, c in poly)),
            ],
        )
        joint = _apply(joint, hot, signal)
    return dict(
        source=source,
        feasible=True,
        vertices=vertices, **extra,
        gain=[float(min(poly)[0]), float(max(poly)[0])],
        reference_C=[temperature(float(lo)), temperature(float(hi))],
        queries={k: _hot(poly, v) for k, v in queries.items()},
        holdouts=held,
        joint_compatible=bool(joint) if checks else None,
    )
