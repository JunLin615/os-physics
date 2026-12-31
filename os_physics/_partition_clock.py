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
    scan = options.pop("opening_scan",1)
    if type(scan) is not int or scan<1:
        raise ValueError("opening_scan requires a positive subdivision count")
    gaps_at = _face_gaps if options.get("split") else _gaps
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
    roots = {}

    def trial(end,sites):
        # Hold left-side conductance until the opening while allowing the
        # mechanical return map to destroy the spring on the open side.
        for item in run(*args,**options,_cuts={**cuts,end:sites}):
            if item[3]["elapsed_s"]==end:
                gap = gaps_at(item[3]["contact"]["samples"])
                if not sites<=gap.keys():
                    raise ValueError("target changed inside opening bracket")
                return max(gap[k] for k in sites),gap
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
            sites = {k for k in previous.keys() & current.keys() if previous[k]<0<=current[k]}
            if right in roots:
                if sites!=cuts[right]:
                    raise ValueError("inconsistent opening after heat replay")
                if gaps_at is _face_gaps:
                    distances = [abs(s["gap_m"]) for s in record["contact"]["samples"]
                                 if "gap_m" in s and (s["source"],s["face"]) in sites]
                    if max(distances)>gap_tol:
                        raise ValueError("split lift-off needs a common face root within opening_gap_m")
                    roots[right]["max_gap_m"] = max(distances)
                record["opening_root"] = roots[right]
            elif sites:
                lo,hi = left,right
                positive,gaps = trial(hi,sites)
                if positive<0:
                    raise ValueError("opening not bracketed with left conductance")
                negative = max(previous[k] for k in sites)
                while hi-lo>tol:
                    f = -negative/(positive-negative)
                    # Safeguard the secant against one-sided stagnation.
                    t = lo+(hi-lo)*min(.95,max(.05,f))
                    if not lo<t<hi:
                        raise ValueError("opening tolerance below time resolution")
                    value,field = trial(t,sites)
                    if value>=0:
                        hi,positive,gaps = t,value,field
                    else:
                        lo,negative = t,value
                crossed = {k for k in sites if gaps[k]>=0}
                cuts[hi] = crossed
                roots[hi] = dict(bracket_s=[lo,hi],sites=[list(k) for k in sorted(crossed)],
                                  end_gap_m=[gaps[k] for k in sorted(crossed)])
                break
            accepted.append(item)
            left,previous = right,current
        else:
            return accepted
