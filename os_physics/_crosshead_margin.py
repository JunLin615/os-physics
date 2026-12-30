"""Exact sign margin on a proposed contact set for the stored binary inputs."""
from fractions import Fraction as F
import math

from ._halfplane import clip as _clip


def _branch(head, forces):
    x = [F(float(t)) for t in head.x]
    k = [F(float(t)) if f > 0 else F(0) for t,f in zip(head.k, forces)]
    a = F(head.support)+sum(k)
    b = sum(i*j for i,j in zip(k,x))
    c = F(head.torsion)+sum(i*j*j for i,j in zip(k,x))
    det = a*c-b*b

    def response(values):
        rhs = [i*t for i,t in zip(k,values)]
        load = sum(rhs)
        moment = sum(i*j for i,j in zip(rhs,x))
        shift = (c*load-b*moment)/det
        tilt = (a*moment-b*load)/det
        return shift, tilt, [(v-shift-z*tilt)*(1 if spring else -1)
                for v,z,spring in zip(values,x,k)]

    return k, response


def _validate_modes(modes, n):
    if not isinstance(modes, dict) or not modes:
        raise ValueError("name at least one free overlap perturbation")
    for name, values in modes.items():
        if (not isinstance(name, str) or not name.strip()
                or not isinstance(values, list) or len(values) != n
                or not all(type(t) in (float,int) and math.isfinite(t) for t in values)):
            raise ValueError("give one signed overlap increment per stop and mode")


def margin(head, free, forces, modes):
    _validate_modes(modes, len(free))
    k, response = _branch(head, forces)
    def signed(values):
        return response(values)[2]

    baseline = signed([F(float(t)) for t in free])
    if min(baseline) < 0:
        return dict(status="inconsistent_active_set")
    amplitudes = {name:signed(list(map(F,values))) for name,values in modes.items()}
    changes = [sum(map(abs,col)) for col in zip(*amplitudes.values())]
    result = dict(loaded=[bool(t) for t in k], margin_m=[float(v) for v in baseline],
                  max_change_m=[float(v) for v in changes])
    if min(baseline) == 0:
        return dict(result, status="initial_touch", scale="0", index=baseline.index(0))
    if not any(changes):
        return dict(result, status="invariant")
    scale, idx = min((v/change,i) for i,(v,change) in enumerate(zip(baseline,changes)) if change)
    weights = {name:str(-scale if col[idx]>0 else scale if col[idx]<0 else F(0))
               for name,col in amplitudes.items()}
    return dict(result, status="strict" if scale > 1 else "touch_possible", index=idx,
                scale=str(scale), weights=weights)


def sweep(head, free, direction):
    """Partition [-1,1] using exact branch inequalities and numerical set proposals."""
    d = list(map(F, map(float, free)))
    delta = list(map(F, map(float, direction)))
    pending = [(F(-1), F(1))]
    unresolved, pieces = [], []
    peaks = [(F(-1), F(0)) for _ in free]
    while pending:
        start, end = pending.pop()
        # Midpoint can lie on a degenerate, zero-length branch.
        for fraction in (F(1,2), F(1,3), F(2,3)):
            point = start+(end-start)*fraction
            proposal = head.balance(free+float(point)*direction)
            k, response = _branch(head, proposal)
            u, angle, a = response(d)
            du, turn, b = response(delta)
            lo, hi = start, end
            for base, rate in zip(a, b):
                if rate > 0:
                    lo = max(lo, -base/rate)
                elif rate < 0:
                    hi = min(hi, -base/rate)
                elif base < 0:
                    hi = lo
                    break
            if lo < hi:
                break
        else:
            unresolved.append([str(start), str(end)])
            continue

        def endpoint(z):
            forces = [spring*(base+rate*z) for spring,base,rate in zip(k,a,b)]
            for i, force in enumerate(forces):
                if force > peaks[i][0]:
                    peaks[i] = (force,z)
            return dict(parameter=str(z), compression_N=list(map(float, forces)),
                        translation_m=float(u+du*z), rotation_rad=float(angle+turn*z))

        pieces.append(dict(start=endpoint(lo), end=endpoint(hi),
                           loaded=[bool(s and (v or r)) for s,v,r in zip(k,a,b)]))
        if start < lo:
            pending.append((start, lo))
        if hi < end:
            pending.append((hi, end))
    pieces.sort(key=lambda x: F(x["start"]["parameter"]))
    result = dict(pieces=pieces, unresolved=unresolved)
    if not unresolved:
        result["peaks"] = [dict(force_N=float(f), exact_N=str(f), parameter=str(t)) for f,t in peaks]
    return result


def _portion(polygon):
    return sum((x*v-u*y for (x,y),(u,v) in zip(polygon,polygon[1:]+polygon[:1])), F(0))/8


def _discover(head, directions, square, limit):
    """Partition uncovered fragments by the signs at their exact interior points."""
    from ._crosshead_exact import _balance

    pending = [square]
    seen = set()
    for attempt in range(limit):
        polygon = pending.pop()
        x, y = (sum(col)/len(polygon) for col in zip(*polygon))
        point = [a+b*x+c*y for a,b,c in zip(*directions)]
        (loads, _, _, _), _ = _balance(head, point, [False]*len(point))
        mask = tuple(f > 0 for f in loads)
        if mask not in seen:
            seen.add(mask)
            yield mask
        # Each child violates the first failed inequality in its interior.
        # Even a centroid exactly on a simultaneous touch is admissible.
        _, response = _branch(head, mask)
        for a,b,c in zip(*(response(d)[2] for d in directions)):
            if not (a or b or c):
                continue
            outside = _clip(polygon, -a, -b, -c)
            if _portion(outside):
                pending.append(outside)
            polygon = _clip(polygon, a, b, c)
            if not _portion(polygon):
                break
        if not pending:
            return
    raise ValueError("branch_limit exhausted before exact plane coverage")


def plane(head, free, modes, limit, search="enumerate"):
    """Two arbitrary loads. Verify exact coverage of the square."""
    from itertools import product
    if not isinstance(modes, dict) or len(modes) != 2:
        raise ValueError("give exactly two named overlap directions")
    if search not in ("enumerate", "adaptive") or type(limit) is not int or limit < 1:
        raise ValueError("choose enumerate or adaptive with positive integer branch_limit")
    if search == "enumerate" and (1 << len(free)) > limit:
        raise ValueError("need branch_limit of at least 2 to the power of the number of stops")
    directions = [list(map(F, map(float, free)))]
    _validate_modes(modes, len(free))
    directions.extend(list(map(F, values)) for values in modes.values())
    square = [(F(x),F(y)) for x,y in ((-1,-1),(1,-1),(1,1),(-1,1))]
    peaks = [(F(-1), None) for _ in free]
    regions = []
    coverage = F(0)
    masks = (_discover(head, directions, square, limit) if search == "adaptive"
             else product((False,True), repeat=len(free)))
    for mask in masks:
        k, response = _branch(head, mask)
        lines = list(zip(*(response(d)[2] for d in directions)))
        polygon = square
        for active, line in zip(mask, lines):
            # A permanent touch has zero load throughout. Count it as inactive.
            if active and not any(line):
                polygon = []
                break
            polygon = _clip(polygon,*line)
            if len(polygon) < 3:
                break
        if len(polygon) < 3:
            continue
        portion = _portion(polygon)
        if not portion:
            continue
        coverage += portion
        regions.append(dict(loaded=list(mask), area_fraction=str(portion),
                            vertices=[[str(x),str(y)] for x,y in polygon]))
        for i,(a,b,c) in enumerate(lines):
            for x,y in polygon:
                force = k[i]*(a+b*x+c*y)
                if force > peaks[i][0]:
                    peaks[i] = force, (x,y)
    if coverage != 1:
        raise ArithmeticError("inconsistent branch coverage")
    return dict(axes=list(modes), regions=regions,
                peaks=[dict(force_N=float(f), exact_N=str(f), parameters=list(map(str,point)))
                       for f,point in peaks])
