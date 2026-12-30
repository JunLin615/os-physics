"""Trace principal-stress support volumes through different numerical stacks."""
import argparse
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np

from os_physics import _thermal_extrema as extrema
from os_physics.project import loads
from .layer_crossing import run


def capture(n):
    """Observe, without replacing, the original support calculation."""
    cells = []
    original = extrema._support_volume

    def observe(score, field, volumes, allowance, kind, **kwargs):
        value = original(score, field, volumes, allowance, kind, **kwargs)
        if kind == "tension":
            mask, projected = extrema._projections(score, field, allowance, kind)
            tensor = field.reshape(-1, 4, 6)[mask][..., [[0, 3, 5], [3, 1, 4], [5, 4, 2]]]
            direction = np.linalg.eigh(tensor)[1][..., -1]
            cells.append(dict(score=score.tolist(), field=field.tolist(), volumes=volumes.tolist(),
                              allowance=allowance, active=mask.tolist(), axis=direction.tolist(),
                              projected=projected.tolist(), support=value))
        return value

    with patch.object(extrema, "_support_volume", observe):
        result = run(n, True)
    for row, bounds, actual in zip(cells, result["bands_m3"]["principal_max"],
                                   result["supported_m3"]["principal_max"], strict=True):
        row.update(bounds=bounds, actual=actual)
    return cells


def replay(row, axis=None, projected=None):
    """Hold the piece mask fixed. Replace only directions or the full projection."""
    score, field, volumes = (np.asarray(row[k]) for k in ("score", "field", "volumes"))
    mask = np.asarray(row["active"])
    if projected is None:
        tensor = field.reshape(-1, 4, 6)[mask][..., [[0, 3, 5], [3, 1, 4], [5, 4, 2]]]
        direction = np.linalg.eigh(tensor)[1][..., -1]
        if axis is not None:
            direction[...] = axis
        projected = np.einsum("nai,nbij,naj->nab", direction, tensor, direction)
    with patch.object(extrema, "_projections", return_value=(mask, np.asarray(projected))):
        value = extrema._support_volume(score, field, volumes, row["allowance"], "tension")
    inner, outer = row["bounds"]
    return max(inner, min(outer, value))


def contrast(reference, other):
    """Run every replacement on the reference runtime, following one ordered path."""
    comparisons = []
    for a, b in zip(reference, other, strict=True):
        if a["active"] != b["active"]:
            comparisons.append(dict(unresolved="different active pieces"))
            continue
        if replay(a) != a["actual"] or replay(a, projected=a["projected"]) != a["actual"]:
            raise ArithmeticError("reference runtime did not reproduce stored result")
        values = [a["actual"], replay(b), replay(b, axis=b["axis"]),
                  replay(b, projected=b["projected"]), b["actual"]]
        comparisons.append(dict(changed=[k for k in a if a[k] != b[k]],
                                path_m3=values, delta_m3=[y-x for x, y in zip(values, values[1:])]))
    return comparisons


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare", type=Path, nargs=2)
    args = parser.parse_args()
    if args.compare:
        a, b = [loads(p.read_text()) for p in args.compare]
        report = {k: contrast(a[k], b[k]) for k in ("3", "6")}
    else:
        report = {n: capture(n) for n in (3, 6)}
    print(json.dumps(report, allow_nan=False))
