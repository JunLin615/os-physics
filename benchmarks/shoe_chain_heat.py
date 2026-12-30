"""Which stroke records must be revisited to hit every excluded interval?"""
import argparse
from fractions import Fraction as Q
import json
import math
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np

from os_physics.monitor_bracket import _round
from os_physics.project import loads
from os_physics.shear_ramp import advance
from os_physics.surface_contact import _release
from .shoe_continuity import _cell, _clip, _end, audit, replay
from .shoe_partner_common_heat import SHOE_SHARE


def conflicts(strokes):
    """Minimal detected intervals with inclusive stroke indices."""
    iv = MPIntervalContext()
    iv.prec = 192
    links = list(audit(strokes))

    def vector(row, key):
        return [_cell(iv, x, True) for x in row[key]]

    # Search from the latest start. A conflict already detected on
    # a shorter suffix also excludes every interval containing it.
    stop = len(links)
    for first in reversed(range(len(links))):
        s = vector(strokes[first], "initial_Pa")
        a = _cell(iv, strokes[first]["cap_Pa"][0], True)
        for j in range(first, stop):
            flag = links[j]["all"]
            if flag in ("gap", "changed_cap", "zero_cap"):
                break
            b = _cell(iv, strokes[j]["cap_Pa"][1], True)
            v = vector(strokes[j], "change_Pa")
            status, end = _end(iv, s, v, a, b)
            if end is None and status != "outside_start":
                break
            target = vector(strokes[j+1], "initial_Pa")
            if end is None:
                reason = "outside_start"
            elif any(x.b < y.a or y.b < x.a for x, y in zip(end, target)):
                reason = "components"
            else:
                s = [_clip(iv, x, y.a, y.b) for x, y in zip(end, target)]
                norm = iv.sqrt(sum(x**2 for x in s))
                if norm.a > b.b or (status == "slip" and norm.b < b.a):
                    reason = "radius"
                else:
                    # All sliding exits lie on the rim. Stick only
                    # constrains the shared cap from below.
                    a = _clip(iv, b, norm.a, norm.b if status == "slip" else b.b)
                    continue
            last = j if end is None else j+1
            stop = last-1
            yield dict(first=first, last=last, reason=reason, local=flag)
            break


def cover(intervals, costs):
    """Minimum-weight interval stabbing with nonnegative rational costs."""
    intervals = tuple(intervals)
    weights = list(map(Q, costs))
    if any(w < 0 for w in weights) or any(not 0 <= a <= b < len(weights) for a, b in intervals):
        raise ValueError("expected nonnegative work and valid intervals")
    best = [(Q(), ()) for _ in range(len(weights)+1)]
    for start in reversed(range(len(weights))):
        # First uncovered interval by right endpoint. After choosing i
        # in it, all remaining intervals starting at or before i are hit.
        first = min(((b, a) for a, b in intervals if a >= start), default=None)
        if first is not None:
            b, a = first
            best[start] = min((weights[i]+best[i+1][0], (i,)+best[i+1][1])
                              for i in range(a, b+1))
    return best[0]


def _loss(row):
    a, b = row["cap_Pa"]
    s, v = [np.asarray(row[k]) for k in ("initial_Pa", "change_Pa")]
    k = row["stiffness_Pa_m"]
    if not b:
        return float(_release(s, v, a, k)[1])
    if not a:
        return .5*b*(max(0., math.hypot(*v)-b)/k)
    return advance(s, v, a, b, k)["loss_J_m2"]


def _budget(amount):
    def box(value):
        return [_round(value, -1), _round(value)]
    return dict(total_J=box(amount), shoe_J=box(Q(SHOE_SHARE)*amount),
                platen_J=box((1-Q(SHOE_SHARE))*amount))


def study(rows):
    records = []
    total = touched = minimum = Q()
    cardinality = 0
    for position, area, data in replay(rows):
        strokes = data["strokes"]
        costs = [Q(area)*Q(_loss(r)) for r in strokes]
        issues = list(conflicts(strokes))
        pairs = [(r["first"], r["last"]) for r in issues]
        hit = sorted({i for a, b in pairs for i in range(a, b+1)})
        value, selected = cover(pairs, costs)
        count = int(cover(pairs, [1]*len(costs))[0])
        cardinality += count
        total += sum(costs)
        touched += sum(costs[i] for i in hit)
        minimum += value
        records.append(dict(shoe_yz_m=position, conflicts=issues, selected=selected,
                            minimum_count=count, minimum=_budget(value),
                            work_J=[_budget(w)["total_J"] for w in costs]))
    issues = [item for r in records for item in r["conflicts"]]
    return dict(intervals=len(issues), longer=sum(i["last"]-i["first"] > 1 for i in issues),
                minimum_count=cardinality, minimum=_budget(minimum), union=_budget(touched),
                replay=_budget(total), shoe_share=SHOE_SHARE, records=records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("motion", type=Path)
    source = loads(parser.parse_args().motion.read_text())
    print(json.dumps(study(source if isinstance(source, list) else source["corrected"]),
                     allow_nan=False))
