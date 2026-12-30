"""Separate a common Coulomb radius from projection at a changing radius."""
import argparse
from collections import Counter
from fractions import Fraction as Q
import json
import math
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext

from os_physics.monitor_bracket import _round
from os_physics.project import loads
from .shoe_continuity import _cell, _clip, _end, audit, replay


def _storage(before, after, stiffness):
    def limits(x):
        return [(Q(x)+Q(math.nextafter(x, y)))/2 for y in (0., math.inf)]
    bl, bh = limits(before)
    cl, ch = limits(after)
    return [max(Q(), x*x-y*y)/(2*Q(stiffness)) for x, y in ((bl, ch), (bh, cl))]


def _check(iv, initial, change, a, b, target, radius):
    status, end = _end(iv, initial, change, a, b, rim_cap=radius)
    if status != "slip":
        return status
    norm = iv.sqrt(sum(x**2 for x in target))
    if norm.b < radius.a or norm.a > radius.b:
        return "excluded_radius"
    if any(x.a > y.b or x.b < y.a for x, y in zip(end, target)):
        return "excluded_components"
    return "overlap"


def compare(left, right):
    """Two time-adjacent strokes with distinct positive caps and one stiffness."""
    iv = MPIntervalContext()
    iv.prec = 192
    a, b = [_cell(iv, x, True) for x in left["cap_Pa"]]
    c = _cell(iv, right["cap_Pa"][0], True)
    k = left["stiffness_Pa_m"]
    if (k != right["stiffness_Pa_m"] or not 0 < k < math.inf or a.a <= 0
            or b.a <= 0 or c.a <= 0 or left["cap_Pa"][1] == right["cap_Pa"][0]):
        raise ValueError("expected a positive cap change and common positive stiffness")
    s = [_cell(iv, x, True) for x in left["initial_Pa"]]
    v = [_cell(iv, x, True) for x in left["change_Pa"]]
    target = [_cell(iv, x, True) for x in right["initial_Pa"]]
    if any(len(row) != 2 for row in (s, v, target)):
        raise ValueError("expected two shear components")
    if b.a > c.b or c.a > b.b:
        common = "disjoint"
    else:
        shared = _clip(iv, b, c.a, c.b)
        common = _check(iv, s, v, a, shared, target, shared)
    # Radial projection only changes the modulus, preserving direction.
    radius = iv.mpf([min(b.a, c.a), min(b.b, c.b)])
    projected = _check(iv, s, v, a, b, target, radius)
    storage = None
    if projected in ("overlap", "excluded_radius", "excluded_components"):
        storage = _storage(left["cap_Pa"][1], right["cap_Pa"][0], k)
    return common, projected, storage


def _box(values):
    return [_round(values[0], -1), _round(values[1])]


def study(rows):
    items = []
    total = [Q(), Q()]
    for position, area, data in replay(rows):
        strokes = data["strokes"]
        for link in audit(strokes):
            if link["all"] != "changed_cap":
                continue
            index = link["index"]
            p, q = strokes[index:index+2]
            common, projected, density = compare(p, q)
            if density is not None:
                total = [x+Q(area)*y for x, y in zip(total, density)]
            items.append(dict(shoe_yz_m=position, index=index, leg=p["leg"], next_leg=q["leg"],
                              caps_Pa=[p["cap_Pa"][1], q["cap_Pa"][0]], common=common,
                              projected=projected, storage_drop_J_m2=None if density is None
                              else _box(density)))
    return dict(changes=len(items), records=items, sliding_storage_drop_J=_box(total),
                common=Counter(x["common"] for x in items),
                projected=Counter(x["projected"] for x in items))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("motion", type=Path)
    source = loads(parser.parse_args().motion.read_text())
    print(json.dumps(study(source if isinstance(source, list) else source["corrected"]),
                     allow_nan=False))
