"""Independent mass intervals on every active shear chord, including sticking."""
from fractions import Fraction as Q

import numpy as np

from .contact_trace import trace, _envelope
from .slip_work import _bounds, _interval, _timing


def _segments(stroke, divisions, panels, timing=False):
    a, b = map(Q, stroke["cap_Pa"])
    s, v = (tuple(map(Q, stroke[key])) for key in ("initial_Pa", "change_Pa"))
    k = Q(stroke["stiffness_Pa_m"])
    start, end = map(Q, stroke["fraction"])
    bary = np.asarray(stroke["bary"])
    for j in range(divisions):
        lo, hi = Q(j, divisions), Q(j+1, divisions)
        profile = [] if timing else None
        result = _bounds(s, v, a, b, k, lo, hi, panels, profile)
        if result is None:
            raise ValueError("outside initial disk in independent replay, check disk_storage")
        bounds, onset = result
        if not bounds[1]:
            continue
        # Restrict support to possible sliding, retaining the full mass interval.
        left = start+(end-start)*max(lo, onset[0])
        right = start+(end-start)*hi
        window = _interval((left, right))
        centre, radius = _envelope(bary, *window)
        piece = dict(work_range_J_m2=_interval(bounds), nodes=stroke["nodes"],
                     fraction=window, centre=centre, radius=radius)
        if timing and window[1] > window[0]:
            centroid = _timing(profile, a, b, k, bounds)["centroid"]
            # Map into local support coordinates before converting to floats.
            x, y = map(Q, window)
            means = [(start+(end-start)*Q(t)-x)/(y-x) for t in centroid]
            piece.update(mean_fraction=_interval((max(Q(0), means[0]), min(Q(1), means[1]))),
                         bary=bary)
        yield bounds, piece


def independent(path, divisions, panels, area, timing=False):
    if any(type(i) is not int or i < 1 for i in (divisions, panels)):
        raise ValueError("positive integer stroke divisions and integration panels required")
    r = trace(path["platen_reference_yz_m"], path["faces"], path["platen_xyz_m"],
              path["point_xyz_m"], path["point_reference_yz_m"], path["kn_Pa_m"],
              path["kt_Pa_m"], path["mu"], reentry=path["reentry"], steps=path.get("steps", 1),
              disk_storage=path.get("disk_storage", False), record_strokes=True, work=False)
    rows = [dict(strokes=0, pieces=[]) for _ in range(len(path["point_xyz_m"])-1)]
    sums = [[Q(), Q()] for _ in rows]
    for stroke in r["strokes"]:
        j = stroke["leg"]
        rows[j]["strokes"] += 1
        for bounds, piece in _segments(stroke, divisions, panels, timing):
            sums[j] = [x+y for x,y in zip(sums[j], bounds)]
            rows[j]["pieces"].append(piece)
    for row, pair in zip(rows, sums):
        row["work_range_J"] = _interval([Q(area)*x for x in pair])
    return rows
