"""Align held thermal and mechanical loads with prescribed motion knots."""
import numpy as np
from scipy.spatial.transform import Rotation, Slerp

from ._partition_spin import matrix
from .overlap import _array


def events(changes, duration):
    last = 0.
    for row in changes:
        t = row["time_s"]
        fields = set(row)-{"time_s"}
        if (type(t) not in (float,int) or not last<t<duration or not fields
                or fields-{"loads_N","cell_power_W"} or any(row[k] is None for k in fields)):
            raise ValueError("give ordered interior load changes on one or both channels")
        last = t
        yield t,row


def _pose(a,b,f,spin):
    result = {}
    for name in sorted(a.keys()|b.keys()):
        if spin:
            pair = Rotation.from_matrix([matrix(table,name) for table in (a,b)])
            if (pair[0].inv()*pair[1]).magnitude()>=np.pi-1e-12:
                raise ValueError("split ambiguous half-turn at an intermediate rotation")
            result[name] = Slerp([0.,1.],pair)(f).as_matrix().tolist()
        else:
            u,v = [_array(t.get(name,[0.]*3),(3,),"translation") for t in (a,b)]
            result[name] = ((1-f)*u+f*v).tolist()
    return result


def align(duration, changes, translations, rotations, start, orientation, extra=()):
    schedule = dict(events(changes,duration))
    n = len(translations)
    ticks = [k*(duration/n) for k in range(n)]+[duration]
    cuts = sorted(schedule.keys() | set(ticks) | set(extra))
    offsets,frames,steps = [],[],[]
    k = 0
    for left,right in zip(cuts,cuts[1:]):
        end,turn = translations[k],rotations[k]
        if right==ticks[k+1]:
            start,orientation = end,turn
            k += 1
        else:
            f = (right-ticks[k])/(ticks[k+1]-ticks[k])
            end,turn = _pose(start,end,f,False),_pose(orientation,turn,f,True)
        offsets.append(end)
        frames.append(turn)
        steps.append((right,right-left,schedule.get(left,{})))
    return offsets,frames,steps


def _gaps(samples):
    return {(s["source"],s["face"],s["quadrature"],s["target"],s["target_face"]):s["gap_m"]
            for s in samples if "gap_m" in s}


def _material_gaps(samples):
    # One fixed material site can change its closest projected target facet.
    return {(s["source"],s["face"],s["quadrature"]):s["gap_m"]
            for s in samples if "gap_m" in s}


def _face_gaps(samples):
    # Quadrature indices change on every subdivision. Use the last
    # compressed sample per source facet for the complete lift-off event.
    gaps = {}
    for s in samples:
        if "gap_m" in s:
            key = s["source"],s["face"]
            gaps[key] = min(gaps.get(key,np.inf),s["gap_m"])
    return gaps


def resolve(run,args,options,duration,count):
    """Replay accepted prefixes from the edit checkpoint to isolate openings."""
    tol = options.pop("opening_time_s")
    close = options.pop("resolve_closing",False)
    if type(close) is not bool:
        raise ValueError("resolve_closing must be boolean")
    scan = options.pop("opening_scan",1)
    if type(scan) is not int or scan<1:
        raise ValueError("opening_scan requires a positive subdivision count")
    gaps_at = _face_gaps if options.get("split") else _gaps
    local = options.pop("material_roots",False)
    if type(local) is not bool or local and (options.get("split") or
            any(p.get("competition")!="minimum_gap" for p in options["pairs"])):
        raise ValueError("material_roots requires fixed sites and minimum_gap pairs")
    if local:
        gaps_at = _material_gaps
    if (type(tol) not in (int,float) or not 0<tol<np.inf
            or options.get("_sweep") is not None or not options.get("release_heat")):
        raise ValueError("positive opening_time_s requires release_heat without replay sensitivity")
    gap_tol = options.pop("opening_gap_m",1e-8)
    if type(gap_tol) not in (float,int) or not 0<gap_tol<np.inf:
        raise ValueError("give positive opening_gap_m")
    knots = sorted({i*(duration/count) for i in range(count)} | {duration} |
                   {t for t,_ in events(options.get("load_changes") or [],duration)})
    cuts = {a+(b-a)*(i/scan):set() for a,b in zip(knots,knots[1:]) for i in range(1,scan)}
    if len(cuts)!=(len(knots)-1)*(scan-1) or cuts.keys() & set(knots):
        raise ValueError("opening scan below time resolution")
    detect = options.pop("translation_windows",False)
    if type(detect) is not bool or detect and not (local and close):
        raise ValueError("translation_windows needs material_roots and resolve_closing")
    if detect:
        from ._partition_front import windows
        for lo,hi in windows(args,options,duration,count):
            if any(lo+tol<s<hi-tol for s in [*cuts,*knots]):
                continue
            t = lo+.5*(hi-lo)
            if not lo+tol<t<hi-tol or any(abs(t-s)<=tol for s in [*cuts,*knots]):
                raise ValueError("translation window below opening time resolution")
            cuts[t] = set()
    roots = {}

    def trial(end,directions):
        # Hold left-side conductance until the opening while allowing the
        # mechanical return map to destroy the spring on the open side.
        for item in run(*args,**options,_cuts={**cuts,end:directions}):
            if item[3]["elapsed_s"]==end:
                gap = gaps_at(item[3]["contact"]["samples"])
                if not directions.keys()<=gap.keys():
                    raise ValueError("target changed inside opening bracket")
                return max(d*gap[k] for k,d in directions.items()),gap
        raise ValueError("unresolved opening trial time")

    while True:
        left = 0.
        accepted = []
        for item in run(*args,**options,_cuts=cuts):
            record = item[3]
            if not accepted:
                previous = gaps_at(record["initial"]["samples"])
            right = record["elapsed_s"]
            current = gaps_at(record["contact"]["samples"])
            directions = {}
            for k in previous.keys() & current.keys():
                if previous[k]<0<=current[k]:
                    directions[k] = 1
                elif close and previous[k]>0>=current[k]:
                    directions[k] = -1
            if right in roots:
                if directions!=cuts[right]:
                    raise ValueError("inconsistent contact event after heat replay")
                for name,root in roots[right].items():
                    if gaps_at is _face_gaps:
                        sites = {tuple(k) for k in root["sites"]}
                        distances = [abs(s["gap_m"]) for s in record["contact"]["samples"]
                                     if "gap_m" in s and (s["source"],s["face"]) in sites]
                        if max(distances)>gap_tol:
                            raise ValueError("split transition needs a common face root within opening_gap_m")
                        root["max_gap_m"] = max(distances)
                    if local:
                        partners = {(s["source"],s["face"],s["quadrature"]):
                                    [s["target"],s.get("target_face")]
                                    for s in record["contact"]["samples"]}
                        root["end_partners"] = [partners[tuple(k)] for k in root["sites"]]
                        root["max_gap_m"] = max(map(abs,root["end_gap_m"]))
                        if root["max_gap_m"]>gap_tol:
                            raise ValueError("material transition exceeds opening_gap_m")
                    record[name] = root
            elif directions:
                lo,hi = left,right
                positive,gaps = trial(hi,directions)
                if positive<0:
                    raise ValueError("contact transition not bracketed with prior conductance")
                negative = max(d*previous[k] for k,d in directions.items())
                while hi-lo>tol:
                    f = -negative/(positive-negative)
                    # Safeguard the secant against one-sided stagnation.
                    t = lo+(hi-lo)*min(.95,max(.05,f))
                    if not lo<t<hi:
                        raise ValueError("opening tolerance below time resolution")
                    value,field = trial(t,directions)
                    if value>=0:
                        hi,positive,gaps = t,value,field
                    else:
                        lo,negative = t,value
                if local and any(d*gaps[k]<0 for k,d in directions.items()):
                    # Symmetric sites can straddle zero by one ulp. Check the
                    # unused part of the requested time bracket before creating
                    # an unresolvably short second thermal step.
                    end = min(right,lo+.99*tol)
                    if hi<end and end-lo<=tol:
                        _,next_gaps = trial(end,directions)
                        def reached(field):
                            return {k for k,d in directions.items() if d*field[k]>=0}
                        if (reached(gaps)<reached(next_gaps)
                                and all(abs(next_gaps[k])<=gap_tol for k in reached(next_gaps))):
                            hi,gaps = end,next_gaps
                cuts[hi] = {k:d for k,d in directions.items() if d*gaps[k]>=0}
                roots[hi] = {}
                for sign,name in ((1,"opening_root"),(-1,"closing_root")):
                    sites = sorted(k for k,d in cuts[hi].items() if d==sign)
                    if sites:
                        roots[hi][name] = dict(bracket_s=[lo,hi],sites=[list(k) for k in sites],
                                               end_gap_m=[gaps[k] for k in sites])
                break
            accepted.append(item)
            left,previous = right,current
        else:
            return accepted
