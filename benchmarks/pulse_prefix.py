"""Measure the backward residual sweep alone, excluding the forward solve."""
from fractions import Fraction as Q
import json
from time import process_time

from benchmarks.pulse_projection import consistent
from os_physics._pulse_windows import _adjoint, _exponential, _primitive


def inputs(cycles, pattern):
    data = consistent()
    spec = data["mode_references"]["difference"]
    groups = {tuple(map(Q, t["rates_per_s"]))*cycles: tuple(map(Q, t["weights"]))
              for t in spec["terms"]}
    gates = [tuple(map(Q, gate)) for gate in spec["windows_s"]]*cycles
    gains = list(map(Q, spec["window_gains"]))*cycles
    if pattern == "vary":
        gains = [v*(1+Q(i, 16)) for i, v in enumerate(gains)]
    elif pattern == "skip":
        gains = [v if i % 4 == 0 else Q() for i, v in enumerate(gains)]
    elif pattern != "repeat":
        raise ValueError("unknown prefix study")
    return (data["capacity_J_K"], data["initial_rise_K"], data["segments"]*cycles,
            groups, gates, gains)


def compare(cycles, pattern):
    args = inputs(cycles, pattern)
    result = dict(segments=2*cycles, pattern=pattern)
    for reuse in (False, True):
        _primitive.cache_clear()
        _exponential.cache_clear()
        counts = {}
        start = process_time()
        values = _adjoint(*args, reuse=reuse, counts=counts)
        counts["cpu_s"] = process_time()-start
        if not reuse:
            baseline = values
            result["direct"] = counts
        else:
            if baseline != values:
                raise ArithmeticError("prefix residual changed")
            result["reuse"] = counts
            result["equal_prefixes"] = len(values)
            result["radii_J_s"] = list(map(float, values))
    return result


if __name__ == "__main__":
    print(json.dumps([compare(n, pattern) for n in (1, 2, 4)
                      for pattern in ("repeat", "vary", "skip")], allow_nan=False))
