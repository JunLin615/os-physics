"""Can the end of one affine Coulomb stroke round to the next saved shear?"""
import argparse
from collections import Counter
from fractions import Fraction as Q
import json
import math
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np

from os_physics.contact_trace import trace
from os_physics.project import loads
from .shoe_partner_common_heat import stripes


def _cell(iv, x, vary):
    if type(x) not in (int, float) or not math.isfinite(x) or x != float(x):
        raise ValueError("expected finite binary64 stroke input")
    value = iv.mpf(x)
    if not vary:
        return value
    adjacent = [math.nextafter(x, direction) for direction in (-math.inf, math.inf)]
    if not all(map(math.isfinite, adjacent)):
        raise ValueError("finite adjacent values required")
    return (value+iv.mpf(adjacent))/2


def _clip(iv, x, lo, hi):
    return iv.mpf([max(x.a, lo), min(x.b, hi)])


def _integral(iv, a, b, t):
    # Integral from t to 1 of inverse cap. Decreases in all three inputs.
    def fixed(x, y, start):
        if x == y:
            return (1-start)/x
        return iv.log(y/((1-start)*x+start*y))/(y-x)
    return iv.mpf([fixed(a.b, b.b, t.b).a, fixed(a.a, b.a, t.a).b])


def _end(iv, s, v, a, b, *, rim_cap=None):
    if a.a <= 0 or b.a <= 0:
        return "zero_cap", None
    q = sum(x**2 for x in s)-a**2
    if q.a > 0:
        return "outside_start", None
    trial = [x+y for x, y in zip(s, v)]
    excess = sum(x**2 for x in trial)-b**2
    if excess.b <= 0:
        return "stick", trial
    if excess.a <= 0:
        return "uncertain_exit", None
    # Restrict to admissible starts. The larger-slope root is the exit.
    q = _clip(iv, q, q.a, 0)
    speed2 = sum(y**2 for y in v)
    A = speed2-(b-a)**2
    B = sum(x*y for x, y in zip(s, v))-a*(b-a)
    D = B**2-A*q
    if D.b < 0 or speed2.a <= 0:
        return "unresolved", None
    root = iv.sqrt(_clip(iv, D, 0, D.b))
    if B.a > 0:
        t = -q/(root+B)
    elif A.a > 0:
        t = (root-B)/A
    else:
        return "unresolved", None
    if t.b < 0 or t.a > 1:
        return "unresolved", None
    t = _clip(iv, t, 0, 1)
    radius = a+(b-a)*t
    if radius.a <= 0:
        return "unresolved", None
    speed = iv.sqrt(speed2)
    e, f = (y/speed for y in v)
    x, y = ((p+t*z)/radius for p, z in zip(s, v))
    # tan(theta/2) decays exponentially on the sliding rim.
    along = e*x+f*y
    if along.a <= -1:
        return "unresolved", None
    h = (e*y-f*x)/(1+along)*iv.exp(-speed*_integral(iv, a, b, t))
    c, d = (1-h**2)/(1+h**2), 2*h/(1+h**2)
    radius = b if rim_cap is None else rim_cap
    return "slip", [radius*(e*c-f*d), radius*(f*c+e*d)]


def check(previous, current, mode="all"):
    if mode not in ("fixed", "stress", "all"):
        raise ValueError("unknown rounding mode")
    if previous["cap_Pa"][1] != current["cap_Pa"][0]:
        return "changed_cap"
    iv = MPIntervalContext()
    iv.prec = 192
    s = [_cell(iv, x, mode != "fixed") for x in previous["initial_Pa"]]
    v = [_cell(iv, x, mode == "all") for x in previous["change_Pa"]]
    a, b = [_cell(iv, x, mode == "all") for x in previous["cap_Pa"]]
    target = [_cell(iv, x, True) for x in current["initial_Pa"]]
    if any(len(row) != 2 for row in (s, v, target)):
        raise ValueError("expected two shear components")
    status, end = _end(iv, s, v, a, b)
    if end is None:
        return status
    if status == "slip":
        norm2 = sum(x**2 for x in target)
        if norm2.b < (b**2).a or norm2.a > (b**2).b:
            return "excluded_radius"
    if any(x.b < y.a or x.a > y.b for x, y in zip(end, target)):
        return "excluded_"+status
    return "overlap_"+status


def audit(strokes):
    for j, (p, q) in enumerate(zip(strokes, strokes[1:])):
        leg = p["leg"]
        x, y = p["fraction"][1], q["fraction"][0]
        connected = ((leg == q["leg"] and x == y)
                     or (leg+1 == q["leg"] and x == 1 and y == 0))
        flags = {mode: check(p, q, mode) if connected else "gap"
                 for mode in ("fixed", "stress", "all")}
        u, v = q["initial_Pa"]
        yield dict(index=j, leg=leg, next_leg=q["leg"], fraction=x,
                   outside=Q(u)**2+Q(v)**2 > Q(q["cap_Pa"][0])**2, **flags)


def replay(rows):
    if (len(rows) != 5 or any(any(row[k] != rows[0][k] for k in ("yz_m", "local_faces", "mu"))
            or any(row["partner"][k] != rows[0]["partner"][k] for k in ("kn_Pa_m", "kt_Pa_m"))
            for row in rows)):
        raise ValueError("expected five frames sharing one chart and law")
    yz = np.array(rows[0]["yz_m"])
    platen, shoe = [np.array([r["partner"][k] for r in rows])
                    for k in ("platen_xyz_m", "shoe_xyz_m")]
    state = rows[-1]["partner"]
    for face, N, area in stripes(rows[0], 2, (1e-5, 2e-5, 3e-5)):
        data = trace(yz, rows[0]["local_faces"], platen, N @ shoe[:, face], N @ yz[face],
                     state["kn_Pa_m"], state["kt_Pa_m"], rows[0]["mu"],
                     reentry=state["resident"]["reentry"], record_strokes=True)
        yield (N @ yz[face]).tolist(), float(area), data


def study(rows):
    records = []
    count = 0
    for position, _, data in replay(rows):
        count += len(data["strokes"])
        records.extend(dict(shoe_yz_m=position, **link)
                       for link in audit(data["strokes"]))

    def totals(outside):
        return {key: Counter(r[key] for r in records if not outside or r["outside"])
                for key in ("fixed", "stress", "all")}
    return dict(strokes=count, links=len(records), counts=totals(False),
                outside_counts=totals(True), records=records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("motion", type=Path)
    source = loads(parser.parse_args().motion.read_text())
    print(json.dumps(study(source if isinstance(source, list) else source["corrected"]),
                     allow_nan=False))
