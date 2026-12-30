"""Continuous settling of a linear thermal network and static frame."""

import math

import numpy as np


def _spectrum(network, steady, response, detector=None):
    if network.get("grid") is not None or any(
        network.get(k) for k in ("bars", "enclosures", "radiation", "coolant_streams")
    ):
        raise ValueError(
            "continuous settling requires a linear nodal network of links and baths"
        )
    fixed = {int(i) for i in network.get("fixed_K") or {}}
    free = [i for i in range(len(steady)) if i not in fixed]
    index = {i: j for j, i in enumerate(free)}
    G = np.zeros((len(free), len(free)))
    for i, j, g, *extra in network.get("links", ()):
        if extra and extra[0] != 0:
            raise ValueError("continuous settling requires constant link conductance")
        for a, b in ((i, j), (j, i)):
            if a in index:
                G[index[a], index[a]] += g
                if b in index:
                    G[index[a], index[b]] -= g
    for i, ha, _ in network.get("convection", ()):
        if i in index:
            G[index[i], index[i]] += ha
    scale = np.sqrt(np.asarray(network["capacity_J_K"], float)[free])
    rates, basis = np.linalg.eigh(G / scale[:, None] / scale)
    if not np.all(np.isfinite(rates)) or np.any(rates <= 0):
        raise ArithmeticError("failed to resolve positive thermal decay rates")
    initial = np.asarray(network["initial_K"], float)
    steady = np.asarray(steady, float)
    amplitudes = basis.T @ (scale * (initial - steady)[free])
    # The mechanical response is affine. Use unit thermal directions
    # independently of each mode's initial amplitude.
    sensitivity = []
    translation = []
    for i in free:
        plus, minus = steady.copy(), steady.copy()
        plus[i] += 1
        minus[i] -= 1
        p, m = response(plus), response(minus)
        sensitivity.append(0.5 * (p["pointing_rad"] - m["pointing_rad"]))
        if detector is not None:
            near, baseline = detector
            translation.append(
                0.5
                * (
                    p["structure"]["displacement_m_rad"][near][1]
                    - m["structure"]["displacement_m_rad"][near][1]
                )
                / baseline
            )

    def coefficients(v):
        return amplitudes * ((np.asarray(v) / scale) @ basis)

    return (
        rates,
        coefficients(sensitivity),
        (coefficients(translation) if detector is not None else None),
    )


def _window(rates, spec):
    if (
        not isinstance(spec, dict)
        or spec.keys() != {"delay_s", "width_s"}
        or any(
            type(v) not in (int, float) or not math.isfinite(v) or v < 0
            for v in spec.values()
        )
    ):
        raise ValueError("each detector needs nonnegative delay_s and width_s")
    x = rates * spec["width_s"]
    return np.exp(-rates * spec["delay_s"]) * np.divide(
        -np.expm1(-x), x, out=np.ones_like(x), where=x != 0
    )


def _partition(rates, coefficients, limit, resolution, work=100000):
    # Equal decay rates share the same scalar exponential.
    distinct, starts = np.unique(rates, return_index=True)
    coefficients = (
        np.array([math.fsum(v) for v in np.split(coefficients, starts[1:])])
        if rates.size
        else coefficients
    )
    rates = distinct
    # When total exceeds the limit, use half the limit for the tail.
    total = math.fsum(abs(coefficients))
    horizon = (
        0.0
        if total <= limit
        else (math.log(total) - math.log(limit) + math.log(2)) / min(rates)
    )
    if not math.isfinite(horizon):
        raise ArithmeticError("cannot resolve the thermal decay horizon")
    stack = [(0.0, horizon)] if horizon else []
    intervals = []
    sample = [0.0, math.fsum(coefficients)]
    while stack:
        if work <= 0:
            raise ArithmeticError(
                "continuous settling subdivision exhausted, increase resolution_s"
            )
        work -= 1
        a, b = stack.pop()
        m = a + (b - a) * 0.5
        left = coefficients * np.exp(-rates * a)
        right = coefficients * np.exp(-rates * b)
        low = math.fsum(np.minimum(left, right))
        high = math.fsum(np.maximum(left, right))
        # If the derivative cannot change sign the exact range is
        # attained at the endpoints, even with opposing coefficients.
        if (
            math.fsum(rates * np.minimum(left, right)) >= 0
            or math.fsum(rates * np.maximum(left, right)) <= 0
        ):
            low, high = sorted([math.fsum(left), math.fsum(right)])
        value = math.fsum(coefficients * np.exp(-rates * m))
        if abs(value) > abs(sample[1]):
            sample = [m, value]
        if low >= -limit and high <= limit:
            status = "within"
        elif low > limit or high < -limit:
            status = "outside"
        elif b - a <= resolution or not a < m < b:
            status = "unresolved"
        else:
            stack.extend([(m, b), (a, m)])
            continue
        if intervals and intervals[-1]["state"] == status:
            intervals[-1]["end_s"] = b
        else:
            intervals.append(dict(start_s=a, end_s=b, state=status))
    lower = max((i["end_s"] for i in intervals if i["state"] == "outside"), default=0.0)
    upper = max((i["end_s"] for i in intervals if i["state"] != "within"), default=0.0)
    if abs(sample[1]) > limit:
        lower = max(lower, sample[0])
    return dict(
        intervals=intervals,
        tail_within_from_s=horizon,
        settling_bracket_s=[lower, upper],
        witness=dict(time_s=sample[0], deviation_rad=sample[1]),
    )


def continuous(
    network, steady, response, limit, resolution, windows=None, detector=None
):
    if any(
        type(x) not in (int, float) or not math.isfinite(x) or x <= 0
        for x in (limit, resolution)
    ):
        raise ValueError(
            "continuous settling needs a positive limit and time resolution"
        )
    rates, coeff, translation = _spectrum(
        network, steady, response, detector if windows is not None else None
    )
    result = _partition(rates, coeff, limit, resolution)
    result.update(rates_per_s=rates.tolist(), coefficients_rad=coeff.tolist())
    if windows is not None:
        if not isinstance(windows, dict) or windows.keys() != {"near", "far"}:
            raise ValueError("give both near and far detector windows")
        near, far = (_window(rates, windows[k]) for k in ("near", "far"))
        common = far * coeff
        asynchronous = (near - far) * translation
        measured = common + asynchronous
        result["detectors"] = dict(
            windows=windows,
            common_far_rad=common.tolist(),
            mismatch_rad=asynchronous.tolist(),
            coefficients_rad=measured.tolist(),
            **_partition(rates, measured, limit, resolution),
        )
    return result
