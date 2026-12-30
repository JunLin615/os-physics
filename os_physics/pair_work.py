"""Locate recorded slip work on a moving material chart without assuming a heat rate."""
from fractions import Fraction as Q
from math import fsum

import numpy as np

from .contact_trace import trace
from .slip_work import solve as check_work
from .monitor_bracket import _round
from .pair_impulse import _bounds, _controls


def _exact(array):
    return np.vectorize(Q, otypes=[object])(np.asarray(array, dtype=object))


def _capacity(work, chord):
    """Necessary whole-piece test, including the pre-slip portion."""
    a, b = map(Q, chord["cap_Pa"])
    lo, hi = map(Q, chord["interval"])
    area = (hi-lo)*(a+(b-a)*(lo+hi)/2)
    required = Q(work)*Q(chord["stiffness_Pa_m"])+area*(b-a)
    return required > 0 and required**2 > area**2*sum(Q(x)**2 for x in chord["change_Pa"])


def _classify(relative, ref, faces, limit, interval, depth):
    lo, hi = map(Q, interval)
    if not 0 <= lo < hi <= 1:
        return "unresolved"
    ends = np.array([(1-t)*relative[0]+t*relative[1] for t in (lo, hi)])
    controls = [_controls(ends[:, face], ref[face], limit) for face in faces]
    lower, upper, _, _ = _bounds(controls, depth)
    if lower == 1:
        return "above"
    if upper == 0:
        return "other"
    return "unresolved"


def solve(*, platen_reference_yz_m, faces, platen_xyz_m, point_xyz_m, point_reference_yz_m,
          kn_Pa_m, kt_Pa_m, mu, pair_limit_m, reentry, bins, steps=1, depth=4, disk_storage=False):
    """Attribute last-leg friction loss after replaying all preceding legs."""
    if (type(pair_limit_m) not in (int, float) or not 0 < pair_limit_m < np.inf
            or type(depth) is not int or not 0 <= depth <= 30):
        raise ValueError("positive finite material offset and depth 0 through 30 required")
    data = trace(platen_reference_yz_m, faces, platen_xyz_m, point_xyz_m, point_reference_yz_m,
                 kn_Pa_m, kt_Pa_m, mu, reentry=reentry, steps=steps, last_bins=bins,
                 disk_storage=disk_storage, projected=True, allocation_pieces=True, work_moments=True, chord_inputs=True)
    relative = _exact(platen_xyz_m[-2:])-_exact(point_xyz_m[-2:])[:, None]
    ref = _exact(platen_reference_yz_m)-_exact(point_reference_yz_m)
    ids = np.asarray(faces)
    groups = [[] for _ in range(bins)]
    for piece in data["allocation_pieces"]:
        work = piece["work_J_m2"]
        label = _classify(relative, ref, ids, Q(pair_limit_m), piece["fraction"], depth)
        mean = piece["mean"]
        chord = piece["chord"]
        check = check_work(**{k: chord[k] for k in ("initial_Pa", "change_Pa",
                            "cap_Pa", "stiffness_Pa_m", "interval")}, work_J_m2=work)
        groups[piece["bin"]].append(dict(
            fraction=piece["fraction"], work_J_m2=work, loaded_offset=label,
            stroke_check=check, nodes=piece["nodes"], centre=piece["centre"], radius=piece["radius"],
            over_capacity=None if mean is None else mean["over_capacity"],
            full_span_over=_capacity(work, piece["chord"])))

    def summary(parts):
        low = sum((Q(p["work_J_m2"]) for p in parts if p["loaded_offset"] == "above"), Q())
        high = sum((Q(p["work_J_m2"]) for p in parts if p["loaded_offset"] != "other"), Q())
        return dict(above_J_m2=[_round(low, -1), _round(high)],
                    work_J_m2=fsum(p["work_J_m2"] for p in parts),
                    over_capacity=sum(p["over_capacity"] is True for p in parts),
                    missing=sum(p["over_capacity"] is None for p in parts),
                    full_span_over=sum(p["full_span_over"] for p in parts))

    parts = [p for group in groups for p in group]
    extra = {"storage_changes": data["storage_changes"]} if disk_storage else {}
    return dict(**extra, **summary(parts), trace_loss_J_m2=data["loss_J_m2"][-1],
                bins=[dict(**summary(group), pieces=group) for group in groups])
