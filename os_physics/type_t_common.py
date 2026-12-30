"""Contrast two separately calibrated Type T channels sharing one physical terminal."""

from fractions import Fraction as F

from ._halfplane import clip
from .type_t import temperature
from .type_t_calibration import _fit, _interval, _standards, _voltage


def _chain(ref, channel):
    if (
        not isinstance(channel, dict)
        or channel.keys() != {"gain", "offset_uV", "standards", "reading_uV"}
        or not channel["standards"]
    ):
        raise ValueError("each channel needs gain, offset_uV, standards and reading_uV")
    gain = _interval(channel["gain"])
    if gain[0] <= 0:
        raise ValueError("positive gain required")
    offsets = _interval(channel["offset_uV"])
    reading = _interval(channel["reading_uV"])
    poly, bounds = _fit(ref, *gain, *offsets, _standards(channel["standards"]))
    return poly, bounds, offsets, reading


def _range(chain, r=None):
    poly, _, (b0, b1), (y0, y1) = chain
    if r is not None:
        poly = clip(poly, -b0, r, 1)
        poly = clip(poly, b1, -r, -1)
    return min((y0 - c) / g for g, c in poly), max((y1 - c) / g for g, c in poly)


def _convert(x):
    return temperature(float(x))


def solve(*, source, reference_C, first, second, panels=16):
    """Enclose second minus first hot junction temperature under shared reference."""
    if (
        not isinstance(source, str)
        or not source.strip()
        or type(panels) is not int
        or panels < 1
    ):
        raise ValueError("describe the evidence and give a positive panel count")
    ref = _voltage(reference_C)
    channels = [_chain(ref, c) for c in (first, second)]
    out = dict(source=source, feasible=False)
    if any(not row[0] for row in channels):
        out["inconsistent_standards"] = [None if row[0] else row[1] for row in channels]
        return out
    bounds = [row[1] for row in channels]
    out["separate_reference_C"] = [list(map(_convert, pair)) for pair in bounds]
    lo, hi = max(a for a, b in bounds), min(b for a, b in bounds)
    if lo > hi:
        return out
    separate = [_range(c) for c in channels]
    out["independent_K"] = [
        _convert(separate[1][i]) - _convert(separate[0][1 - i]) for i in (0, 1)
    ]
    cuts = {lo, hi}
    for poly, _, offsets, _ in channels:
        cuts.update(r for g, c in poly for b in offsets if lo < (r := (b - c) / g) < hi)
    cuts = sorted(cuts)
    # In inverse-gain coordinates the objective and constraints are linear.
    # Between breakpoints the optimal values vary affinely with reference EMF.
    sections = [[_range(c, r) for c in channels] for r in cuts]
    result = []
    for i in (0, 1):
        values = [(row[0][1 - i], row[1][i]) for row in sections]
        witness = None
        error = F(0)

        def point(r, x, y):
            nonlocal witness
            first_C, second_C = _convert(x), _convert(y)
            delta = second_C - first_C
            if witness is None or (2 * i - 1) * (delta - witness["difference_K"]) > 0:
                witness = dict(
                    reference_C=_convert(r),
                    hot_C=[first_C, second_C],
                    difference_K=delta,
                )

        point(lo, *values[0])
        for a, b, (x, y), (u, v) in zip(cuts, cuts[1:], values, values[1:]):
            # |(E^{-1})''| <= .5/15^3 over the supported range.
            error = max(error, ((u - x) ** 2 + (v - y) ** 2) / (16 * 15**3 * panels**2))
            for j in range(1, panels + 1):
                t = F(j, panels)
                point(a + (b - a) * t, x + (u - x) * t, y + (v - y) * t)
        result.append(dict(witness=witness, interpolation_K=float(error)))
    out.update(
        feasible=True,
        shared_reference_C=[_convert(lo), _convert(hi)],
        sections=max(0, len(cuts) - 1),
        lower=result[0],
        upper=result[1],
        shared_K=[
            result[i]["witness"]["difference_K"]
            + (2 * i - 1) * result[i]["interpolation_K"]
            for i in (0, 1)
        ],
    )
    return out
