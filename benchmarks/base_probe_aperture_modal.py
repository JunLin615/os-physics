"""Propagate signed aperture controls through a mirrored modal pair."""
import json

import numpy as np
from scipy.linalg import eigh

from .base_probe_aperture_clock import envelope
from .base_probe_aperture_knots import assemble, basis, crossings, paths
from .base_probe_aperture_rational import exact, expand
from .base_probe_aperture_reflect import sensor
from .base_probe_aperture_root import hull, localize, split
from .base_probe_gate_holdout import request


def projections(square, vectors, rational, floating, cutoffs_hz):
    """Form signed differences before the clock and position estimates."""
    full = rational @ vectors
    yield "full", len(square), full
    yield "observation", len(square), (floating-rational) @ vectors
    for hz in cutoffs_hz:
        keep = np.sqrt(square) <= 2*np.pi*hz
        if not keep.any() or keep.all():
            raise ValueError("frequency cut must keep and omit modes")
        yield f"below_{hz}_Hz", int(keep.sum()), full*keep
        yield f"tail_{hz}_Hz", int((~keep).sum()), full*(~keep)


def ranges(blocks):
    """Coefficient hull across all segments and clock cells."""
    c, o, r, e = np.moveaxis(blocks, -1, 0)
    radius = abs(o)+abs(r)+e
    return [float((c-radius).min()), float((c+radius).max())]


def summarize(lines, segments, roots):
    blocks = lines.transpose(0, 2, 1).reshape(len(lines), len(segments), 9, 4)
    result = dict(signal_pm=ranges(blocks[:, :, :5]), slope_pm_mm=ranges(blocks[:, :, 5:]))
    if roots:
        result["crossings"] = [
            crossings([localize(block[:5], block[5:], *bounds)
                       for block, bounds in zip(cell, segments, strict=True)])
            for cell in blocks]
    return result


def root_shift(full, tail, complete, truncated, segments):
    """Estimate full minus truncated root via the tail at the truncated root."""
    def restrict(rows, a, b):
        _, right = split(rows, (a-left)/(right_edge-left))
        inside, _ = split(right, (b-a)/(right_edge-a))
        return hull(inside)

    if len(complete) != 1 or len(truncated) != 1:
        return None
    if not (complete[0]["unique"] and truncated[0]["unique"]):
        return None
    a, b = truncated[0]["possible_mm"]
    c, d = complete[0]["possible_mm"]
    low, high = min(a, c), max(b, d)
    for i, (left, right_edge) in enumerate(segments):
        if left <= low < high <= right_edge:
            slopes = restrict(full[i*9+5:i*9+9], low, high)
            if slopes[0] <= 0 <= slopes[1]:
                return None
            residual = restrict(tail[i*9:i*9+5], a, b)
            shifts = [-value/slope for value in residual for slope in slopes]
            return [min(shifts), max(shifts)]
    return None


def model(data, reflected, segments, cutoffs_hz):
    knots = (50, 50, 75) if reflected else (25, 50, 50)
    direction = np.array([1., 1., -1. if reflected else 1.])
    probe = data["relative_probes"]["side"]
    axis = probe["axis"]
    spline = basis(knots)
    read = expand(axis*direction, exact(knots, segments, reflected))
    floating = sensor(spline, axis, segments, reflected)
    mass, stiffness, load = assemble(spline)
    square, vectors = eigh(stiffness, mass)
    if square[0] <= 0:
        raise ArithmeticError("positive spectrum required")
    drive = np.asarray(data["base_m_s2"])*[0., -1., 1.]*direction
    force = -drive @ load.T @ vectors
    decay = data["mass_per_s"]+data["stiffness_s"]*square
    names, counts, rows = zip(*projections(square, vectors, read, floating, cutoffs_hz))
    lines = envelope(square, np.vstack(rows), force, decay, data["times_s"],
                     probe["readout"]["tau_s"], probe["windows_s"][-1:], divisions=2)
    blocks = dict(zip(names, np.split(lines, len(rows), axis=2), strict=True))
    results = {}
    for name, count in zip(names, counts, strict=True):
        roots = name == "full" or name.startswith("below")
        results[name] = dict(modes=count, **summarize(blocks[name], segments, roots))
    for hz in cutoffs_hz:
        tail, kept = f"tail_{hz}_Hz", f"below_{hz}_Hz"
        results[tail]["root_shift_mm"] = [
            root_shift(full.T, residual.T, complete, truncated, segments)
            for full, residual, complete, truncated in zip(
                blocks["full"], blocks[tail], results["full"]["crossings"],
                results[kept]["crossings"], strict=True)]
    return results


def study(cutoffs_hz=(300, 1000)):
    cutoffs_hz = tuple(cutoffs_hz)
    data = request(False)
    segments = paths((25, 50, 75))
    return {name: model(data, reflected, segments, cutoffs_hz)
            for name, reflected in (("original", False), ("mirror", True))}


if __name__ == "__main__":
    print(json.dumps(study(), allow_nan=False))
