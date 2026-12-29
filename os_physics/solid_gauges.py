"""Evaluate planar instruments on a common series of static solid solves."""
from collections import Counter
from itertools import combinations

import numpy as np

from . import solid
from .patch_motion import solid_surface, strain


def solve(*, structure, times_s, states, gauges, clock_pairs_s=None):
    """Run each load state once, preserving full fields and per-gauge coverage."""
    times = np.asarray(times_s, float)
    if (times.ndim != 1 or len(times) < 2 or len(states) != len(times)
            or not np.isfinite(times).all() or np.any(np.diff(times) <= 0)):
        raise ValueError("need increasing local times and one load state per time")
    if not isinstance(gauges, dict) or not gauges:
        raise ValueError("provide named gauges")
    variable = {"delta_K", "loads_N", "gravity_m_s2", "tractions", "prescribed_m"}
    snapshots = []
    for i, state in enumerate(states):
        if not isinstance(state, dict) or not state.keys() <= variable:
            raise ValueError(f"state {i} must contain only thermal or mechanical load inputs")
        try:
            snapshots.append(solid.solve(**dict(structure, **state)))
        except (ValueError, RuntimeError, ArithmeticError) as exc:
            raise type(exc)(f"state {i}: {exc}") from exc

    counts = Counter(tuple(sorted(face)) for cell in structure["tetrahedra"]
                     for face in combinations(cell, 3))
    readings = {}
    for name, spec in gauges.items():
        try:
            options = dict(spec)
            faces = options.pop("triangles")
            data = solid_surface(frame=structure["frame"], nodes_m=structure["nodes_m"],
                                 triangles=faces, snapshots=snapshots)
            keys = {tuple(sorted(face)) for face in faces}
            if len(keys) != len(faces) or any(counts[key] != 1 for key in keys):
                raise ValueError("select distinct exterior tetrahedron faces")
            if {"mid_edges", "mid_displacement_m"} & options.keys():
                raise ValueError("midpoints come from the common solid")
            readings[name] = strain(**data, times_s=times_s, clock_pairs_s=clock_pairs_s, **options)
        except (ValueError, KeyError, TypeError) as exc:
            raise ValueError(f"gauge {name}: {exc}") from exc
    return dict(frame=structure["frame"], local_times_s=times.tolist(),
                snapshots=snapshots, gauges=readings)
