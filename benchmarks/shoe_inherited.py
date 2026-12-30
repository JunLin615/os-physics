"""Propagate rounded trial and initial shears through complete positive-work and stick chains."""
import argparse
from collections import Counter
from fractions import Fraction as Q
import json
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
from mpmath.libmp import to_rational

from os_physics.project import loads
from .shoe_continuity import _cell, _clip, _end, replay


def _rational(vector):
    return [tuple(Q(*to_rational(x)) for x in v._mpi_) for v in vector]


def _step(iv, state, row, radius):
    a, b = map(iv.mpf, row["cap_Pa"])
    v = [_cell(iv, x, True) for x in row["change_Pa"]]
    if b == 0 or radius == 0:
        return "zero", [iv.mpf(0)]*2, iv.mpf(0)
    if a == 0:
        norm = iv.sqrt(sum(x**2 for x in v))
        if norm.a > b:
            rim = min(radius, b)
            return "closing", [rim*x/norm for x in v], rim
        if norm.b > b:
            return "uncertain_exit", None, None
        status, end = "stick", v
    else:
        status, end = _end(iv, state, v, a, b, rim_cap=min(radius, b))
        if end is None:
            return status, None, None
        if status == "slip":
            return status, end, min(radius, b)
    # Only a drop in cap can project a sticking exit.
    if radius < b:
        norm = iv.sqrt(sum(x**2 for x in end))
        if norm.a > radius:
            return "projected", [radius*x/norm for x in end], radius
        if norm.b > radius:
            return "uncertain_projection", None, None
    return status, end, None


def propagate(strokes):
    """Forward intersections until a gap, uncertain transition or conflict."""
    iv = MPIntervalContext()
    iv.prec = 192
    previous = state = None
    start = 0
    for i, row in enumerate(strokes):
        target = [_cell(iv, x, True) for x in row["initial_Pa"]]
        a = iv.mpf(row["cap_Pa"][0])
        if not i or previous["leg"]+Q(previous["fraction"][1]) != row["leg"]+Q(row["fraction"][0]):
            status, end, rim = "start", None, None
        elif state is None:
            status, end, rim = "restart", None, None
        else:
            status, end, rim = _step(iv, state, previous, a)
        if end is None:
            start = i
            state = target
        elif any(x.a > y.b or x.b < y.a for x, y in zip(end, target)):
            status, state = "components", None
        else:
            state = [_clip(iv, x, y.a, y.b) for x, y in zip(end, target)]
        if state is not None:
            norm = iv.sqrt(sum(x**2 for x in state))
            if norm.a > a or (rim is not None and (norm.b < rim or norm.a > rim)):
                status, state = "radius", None
            elif rim is not None:
                # Contract each component using the other and the rim.
                for j in (0, 1):
                    squared = rim**2-state[1-j]**2
                    if squared.b < 0:
                        status, state = "radius", None
                        break
                    size = iv.sqrt(_clip(iv, squared, iv.mpf(0), squared.b))
                    x = state[j]
                    low = size.a if x.a > -size.a else -size.b
                    high = -size.a if x.b < size.a else size.b
                    if low > high or x.b < low or x.a > high:
                        status, state = "radius", None
                        break
                    state[j] = _clip(iv, x, low, high)
        yield dict(first=start, last=i, status=status), None if state is None else _rational(state)
        previous = row


def key(position, leg, nodes, row):
    return (tuple(position), leg, tuple(nodes), tuple(row["initial_Pa"]),
            tuple(row["change_Pa"]), tuple(row["cap_Pa"]), row["stiffness_Pa_m"])


def links(motion):
    lookup = {}
    traces = []
    for point, _, data in replay(motion):
        strokes = data["strokes"]
        chain = []
        for stroke, (link, cells) in zip(strokes, propagate(strokes), strict=True):
            index = key(point, stroke["leg"], stroke["nodes"], stroke)
            lookup.setdefault(index, []).append((link, cells))
            chain.append(link)
        traces.append(dict(shoe_yz_m=point, strokes=chain))
    return lookup, dict(records=traces, counts=Counter(link["status"]
                        for trace in traces for link in trace["strokes"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("motion", type=Path)
    source = loads(parser.parse_args().motion.read_text())
    print(json.dumps(links(source if isinstance(source, list) else source["corrected"])[1]))
