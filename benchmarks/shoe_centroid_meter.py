"""Compare synthetic direction and midpoint timings under the joint deposit cells."""
import argparse
from collections import Counter
from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np

from os_physics.project import loads
from os_physics.slip_work import _bounds, _timing
from .shoe_joint_hull import _rounding
from .shoe_partner_common_heat import SHOE_SHARE, compare, stripes
from .shoe_segment_capacity import summarize


def staged(row, area):
    w = row["work_J_m2"]
    f, g = (float(area)*x for x in (SHOE_SHARE, 1-SHOE_SHARE))
    if (f*w, g*w) != (row["shoe_J"], row["platen_J"]):
        raise ValueError("expected staged heat products")
    cells = [_rounding(w), [x/Q(f) for x in _rounding(row["shoe_J"])],
             [x/Q(g) for x in _rounding(row["platen_J"])]]
    return max(x[0] for x in cells), min(x[1] for x in cells)


def conditioned(row, area):
    low, high = staged(row, area)
    chord = row["chord"]
    s, v, (a, b), (lo, hi) = [tuple(map(Q, chord[key])) for key in
                                ("initial_Pa", "change_Pa", "cap_Pa", "interval")]
    k = Q(chord["stiffness_Pa_m"])
    profile = []
    result = _bounds(s, v, a, b, k, lo, hi, 8, profile)
    if result is None:
        return "outside_initial_disk", None
    bounds = result[0]
    left = max(bounds[0], low)
    right = min(bounds[1], high)
    if left > right:
        return ("below" if right < bounds[0] else "above"), None
    timing = _timing(profile, a, b, k, bounds, observation=(left, right))
    x, y = [(Q(t)-lo)/(hi-lo) for t in timing["observed_work_centroid"]]
    return "overlap", ((x, y), (left, right), profile)


def check(row, area, times):
    status, data = conditioned(row, area)
    if data is None:
        return dict(status=status)
    (x, y), _, _ = data
    start, end = map(Q, times)
    return dict(status="overlap", direction_excluded=x > end or y < start,
                centre_excluded=not x <= (start+end)/2 <= y,
                midpoint_excluded=not x <= Q(1, 2) <= y)


def study(rows):
    yz = np.asarray(rows[0]["yz_m"])
    cuts = (1e-5, 2e-5, 3e-5)
    areas = {tuple(N @ yz[face]): float(area) for face, N, area in stripes(rows[0], 2, cuts)}
    capture = {}
    compare({"path": rows}, bins=2, allocation=1, strip_order=2, cuts_m=cuts,
            plate_capture=capture, work_moments=True, chord_inputs=True)
    pieces = capture["path"]
    records = summarize(pieces, details=True)["records"]
    audits = []
    for record, (_, _, piece) in zip(records, pieces, strict=True):
        area = areas[tuple(record["shoe_yz_m"])]
        flags = check(record, area, piece["mean"]["direction_bound"]["time"])
        audits.append(dict(piece=record["piece"], **flags))
    return dict(status=Counter(x["status"] for x in audits),
                excluded={key: sum(r.get(key+"_excluded", False) for r in audits)
                          for key in ("direction", "centre", "midpoint")}, records=audits)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("motion", type=Path)
    data = loads(parser.parse_args().motion.read_text())
    print(json.dumps(study(data if isinstance(data, list) else data["corrected"]), allow_nan=False))
