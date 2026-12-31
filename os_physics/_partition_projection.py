"""Material-site contact histories for prescribed rigid motion."""
from fractions import Fraction
from itertools import combinations
from math import fsum

import numpy as np

from . import follower_contact as contact
from .overlap import TRIANGLE_RULE


def _line(values):
    # Order even nearly coincident cuts on the rounded endpoint data.
    a, b = map(Fraction, values)
    return a, b-a


def _at(line, t):
    return line[0] + t*line[1]


def _candidate(points, triangle, travel, normal, dual, reach):
    d = points - triangle[0] - travel
    uv = d @ dual
    gap = d @ normal
    # Match the search box and the barycentric allowance of _nearest.
    checks = np.column_stack((1-uv.sum(axis=1)+1e-12, uv+1e-12,
                              reach+gap, reach-gap,
                              d+reach-(triangle-triangle[0]).min(axis=0),
                              (triangle-triangle[0]).max(axis=0)+reach-d))
    if (checks.max(axis=0)<0).any():
        return None
    lo, hi = Fraction(0), Fraction(1)
    for values in checks.T:
        if min(values)<0:
            a, slope = _line(values)
            if slope>0:
                lo = max(lo, -a/slope)
            else:
                hi = min(hi, -a/slope)
    if lo<=hi:
        return lo, hi, _line(gap)


def _cuts(hits):
    times = {Fraction(0), Fraction(1)}
    for lo, hi, (a,b) in hits.values():
        times.update((lo,hi))
        if b and lo < -a/b < hi:
            times.add(-a/b)
    for (lo,hi,(a,b)), (left,right,(c,d)) in combinations(hits.values(),2):
        if b!=d and max(lo,left) < (c-a)/(b-d) < min(hi,right):
            times.add((c-a)/(b-d))
    return sorted(times)


def _winner(hits, t):
    return min(((_at(line,t),key) for key,(lo,hi,line) in hits.items() if lo<=t<=hi),
               default=(None,None))[1]


def _state(hits, partner, t):
    if partner is None:
        return dict(partner=None, gap_m=None, state="unprojected")
    gap = _at(hits[partner][2], t)
    return dict(partner=list(partner), gap_m=float(gap),
                state="pressed" if gap<0 else "open" if gap>0 else "touching")


def _history(hits, start, end, area, laws):
    cuts = _cuts(hits)
    def seconds(t):
        return float((1-t)*Fraction(start)+t*Fraction(end))

    spans, events = [], []
    winners = [_winner(hits, (a+b)/2) for a,b in zip(cuts,cuts[1:])]
    for a,b,key in zip(cuts,cuts[1:],winners):
        left, right = seconds(a), seconds(b)
        mid = _state(hits,key,(a+b)/2)
        dt = float((b-a)*(Fraction(end)-Fraction(start)))
        force = 0.
        if mid["state"]=="pressed":
            force = -area*laws[key[0]]["kn_Pa_m"]*mid["gap_m"]
        spans.append(dict(interval_s=[left,right], duration_s=dt, partner=mid["partner"],
                          state=mid["state"], unresolved=left==right,
                          gap_m=[_state(hits,key,u)["gap_m"] for u in (a,b)],
                          normal_impulse_Ns=force*dt))
    for k,t in enumerate(cuts):
        at = _state(hits,_winner(hits,t),t)
        before = _state(hits,winners[k-1],t) if k else None
        after = _state(hits,winners[k],t) if k<len(winners) else None
        isolated = [list(key) for key,(lo,hi,_) in hits.items() if lo==hi==t]
        grazing = bool(before and after and at["state"]=="touching"
                       and spans[k-1]["state"]==spans[k]["state"]=="open")
        events.append(dict(time_s=seconds(t), before=before, at=at, after=after,
                           isolated_candidates=isolated, grazing=grazing))
    return spans, events


def audit(args, options, duration, count):
    from .partition_contact import _patches
    from ._partition_skin import translate
    mesh, trace, lookup, capacity = args[:4]
    initial, fixed, fields = args[6], args[9], args[15]
    x = np.asarray(mesh["nodes_m"],float)
    saved = options.get("skin_history") if options.get("carry") else None
    order = options.get("projection_order")
    if order is not None and (type(order) is not int or order<2):
        raise ValueError("projection_order needs a polynomial degree of at least two")
    if ((len(fixed)!=x.size and "elastic_substeps" not in options) or options.get("split")
            or any("memory" in v for v in fields.values())
            or any(p.get("competition")!="minimum_gap" for p in options["pairs"])):
        raise ValueError("projection_windows requires fully fixed static motion, "
                         "minimum_gap and unsplit sites")
    cells = np.asarray(mesh["tetrahedra"])
    rows,_ = _patches(mesh,options["skins"],lookup,cells,x)
    ids = np.empty(len(capacity),int)
    ids[trace] = cells
    search = contact._search(options["skins"],options["pairs"],allow_friction=True)
    poses = options.get("translations_m")
    if poses is None or len(poses)!=count:
        raise ValueError("give translations at each window endpoint")
    start = saved["translations_m"] if saved is not None else options.get("start_m")
    a = translate(mesh, poses[0] if start is None else start)
    skins = {k:contact._skin(v,x[ids],initial) for k,v in rows.items()}
    turns = options.get("rotations")
    orientation = (saved.get("rotations",{} if turns is not None else None)
                   if saved is not None else options.get("start_rotations"))
    spin = turns is not None or orientation is not None
    if spin:
        from ._partition_spin import frames, world
        from ._partition_arc import history
        if turns is None:
            turns = [orientation]*count
        if len(turns)!=count:
            raise ValueError("one set of rotations per substep")
        before = frames(mesh,turns[0] if orientation is None else orientation)
    histories = []
    previous = {}
    for index,pose in enumerate(poses):
        b = translate(mesh,pose)
        left = index*(duration/count)
        right = duration if index+1==count else (index+1)*(duration/count)
        if spin:
            after = frames(mesh,turns[index])
            placed = world(before,x)[ids]
            receivers = {k:contact._skin(v,placed,initial) for k,v in rows.items()}
        for source,laws in search.items():
            skin = skins[source]
            for i,tri in enumerate(skin["tri"]):
                node = ids[rows[source][i,0]]
                for q,w in enumerate(TRIANGLE_RULE):
                    area = float(skin["area"][i]/3)
                    if spin:
                        spans,events = history(w @ tri,skin["n"][i],node,receivers,ids,
                                               a,b,before,after,left,right,area,laws,order)
                    else:
                        points = w @ tri + np.stack((a[node],b[node]))
                        hits = {}
                        for name,law in laws.items():
                            other = skins[name]
                            for j,n in enumerate(other["n"]):
                                if n @ skin["n"][i]>=0:
                                    continue
                                target = ids[rows[name][j,0]]
                                hit = _candidate(points,other["tri"][j],np.stack((a[target],b[target])),
                                                 n,other["dual"][j],law["search_m"])
                                if hit is not None:
                                    hits[name,j] = hit
                        spans,events = _history(hits,left,right,area,laws)
                    site = source,i,q
                    if site in previous:
                        prior = previous[site]
                        tail,head = prior["events"][-1],events[0]
                        tail["after"] = head["after"]
                        head["before"] = tail["before"]
                        tail["grazing"] = head["grazing"] = (
                            head["at"]["state"]=="touching"
                            and prior["spans"][-1]["state"]==spans[0]["state"]=="open")
                    previous[site] = dict(site=list(site), knot=index, area_m2=area,
                                          spans=spans, events=events)
                    histories.append(previous[site])
        a = b
        if spin:
            before = after
    spans = [s for row in histories for s in row["spans"]]
    return dict(histories=histories, unresolved=any(s["unresolved"] for s in spans),
                normal_impulse_Ns=fsum(s["normal_impulse_Ns"] for s in spans))


def schedule(report, options, duration, count, tolerance):
    """Align every site with common solve times, preserving motion and load knots."""
    from bisect import bisect_left
    from ._partition_clock import events

    if (type(tolerance) not in (int,float) or not 0<=tolerance<np.inf
            or "opening_time_s" in options or options.get("_sweep") is not None
            or options.get("joint") is not None or options.get("release_heat") and any(
                p.get("friction",{}).get("reentry_rate_per_s") is not None
                for p in options["pairs"])):
        raise ValueError("projection_step_s requires finite nonnegative merge tolerance, "
                         "no opening scan, joint, sweep or combined release_heat and reentry decay")
    if report["unresolved"]:
        raise ValueError("unresolved projection spans, inspect projection_windows without projection_step_s")
    mandatory = sorted({i*(duration/count) for i in range(count)} | {duration} |
                       {t for t,_ in events(options.get("load_changes") or [],duration)})
    ticks = set(mandatory)
    snapped = {}
    last = None
    for t in sorted({e["time_s"] for h in report["histories"] for e in h["events"]}):
        if t in ticks:
            last = t
        else:
            i = bisect_left(mandatory,t)
            near = min(mandatory[i-1:i+1],key=lambda x: abs(x-t))
            if abs(near-t)<=tolerance:
                snapped[t] = near
            elif last is not None and t-last<=tolerance:
                snapped[t] = last
            else:
                ticks.add(t)
                last = t
    ticks = sorted(ticks)
    report["merged_s"] = [[t,v] for t,v in snapped.items()]
    report["collapsed_spans"] = 0
    steps = {t:{} for t in ticks[1:]}
    for h in report["histories"]:
        key = tuple(h["site"])
        for span in h["spans"]:
            a,b = (snapped.get(t,t) for t in span["interval_s"])
            if a==b:
                report["collapsed_spans"] += 1
                continue
            if b<a:
                raise ValueError("projection merge reverses interval, reduce projection_step_s")
            for i in range(bisect_left(ticks,a)+1,bisect_left(ticks,b)+1):
                partner = span["partner"]
                gaps = [None,None]
                extra = {}
                if "arc" in span:
                    from ._partition_arc import _value, mean
                    curve = span["arc"]
                    row,angle = curve["coefficients_m"],curve["angle_rad"]
                    u,v = curve["fraction"]
                    lo,hi = [u+(v-u)*((t-a)/(b-a)) for t in ticks[i-1:i+1]]
                    gaps = [_value(row,angle,t) for t in (lo,hi)]
                    if ticks[i-1]==a:
                        gaps[0] = span["gap_m"][0]
                    if ticks[i]==b:
                        gaps[1] = span["gap_m"][1]
                    extra["mean_gap_m"] = mean(row,angle,lo,hi)
                elif partner:
                    g,h1 = span["gap_m"]
                    gaps = [((b-t)*g+(t-a)*h1)/(b-a) for t in ticks[i-1:i+1]]
                steps[ticks[i]][key] = dict(partner=partner,gap_m=gaps,state=span["state"],**extra)
    return steps


def project(site, skins, previous, window):
    """Use the same interior winner at both limits, even on a shared edge."""
    if window["partner"] is None:
        return None, None
    a,i,q = site
    b,j = window["partner"]
    left,right = skins[a],skins[b]
    def shape(x,y,dual):
        d = TRIANGLE_RULE[q] @ x[left["rows"][i]] - y[right["rows"][j,0]]
        uv = d @ dual
        v = np.maximum(0.,np.r_[1-uv.sum(),uv])
        return v/v.sum()
    end = shape(left["x"],right["x"],right["dual"][j])
    # During edit transfer only the incoming end of the last span is needed.
    # Snapshot skins have independent local node numbering.
    start = end
    if previous is not None:
        tri = previous[right["rows"][j]]
        start = shape(previous,previous,np.linalg.pinv(tri[1:]-tri[0]))
    gap = window.get("mean_gap_m",sum(window["gap_m"])/2)
    return ((gap,b,j,gap,end),1), start.tolist()
