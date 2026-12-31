"""Free sliding valve spools with actuator impulses and a covered port."""
import argparse
import json
from math import ceil, isfinite, ulp

import numpy as np

from . import parallel_cycle


def _path(v, delta, dt):
    length, seat, mass, e = (v[k] for k in ("travel_m","overlap_m","mass_kg","restitution"))
    x, u = v["position_m"], v["speed_m_s"]
    if (not all(map(isfinite,(length,seat,mass,e,x,u,delta))) or not 0 < seat < length
            or not 0 <= x <= length or not 0 <= e <= 1 or mass <= 0):
        raise ValueError("check travel, positive seat overlap, mass, position and restitution")
    kick = dict(impulse_N_s=mass*delta, work_J=mass*delta*(u+.5*delta))
    u += delta
    t = 0.
    hits = []
    knots = [(t,x)]
    while u and t < dt:
        wall = length if u > 0 else 0.
        arrival = t+(wall-x)/u
        if abs(arrival-dt) <= 8*ulp(dt):
            arrival = dt
        if arrival <= t and wall != x:
            raise ValueError("unresolved stop clock")
        if min(x,wall) < seat < max(x,wall):
            crossing = t+(seat-x)/u
            if crossing < dt:
                knots.append((crossing,seat))
        if arrival > dt:
            break
        t, x = arrival, wall
        if t:
            knots.append((t,x))
        after = -e*u
        hits.append(dict(offset_s=t, position_m=x, before_m_s=u, after_m_s=after,
                         support_N_s=mass*(u-after), heat_J=.5*mass*(u*u-after*after)))
        u = after
    if t < dt:
        x = x+(dt-t)*u
        knots.append((dt,x))
    v.update(position_m=x,speed_m_s=u)
    times, positions = zip(*knots)
    fractions = np.clip((np.array(positions)-seat)/(length-seat),0.,1.)
    return times, fractions, dict(kick=kick, hits=hits, position_m=x, speed_m_s=u)


def compile_case(*, case, valves, max_step_s):
    """Return a parallel_cycle job plus an independent mechanical event ledger."""
    if len(valves) != len(case["lines"]) or not 0 < max_step_s < np.inf:
        raise ValueError("give one valve per line and positive aperture step limit")
    valves = [dict(v) for v in valves]
    manifold = case["manifold"]
    commands, ledger = [], []
    start = clock = 0.
    for source in manifold["commands"]:
        cmd = source.copy()
        dt = cmd.pop("duration_s")
        kicks = cmd.pop("delta_m_s",[0.]*len(valves))
        if ("conductance_fraction" in cmd or len(kicks) != len(valves)
                or not 0 < dt < np.inf):
            raise ValueError("give duration and optional spool speed increments instead of fractions")
        paths = [_path(v, d, dt) for v,d in zip(valves,kicks)]
        ledger.append(dict(start_s=start, duration_s=dt, valves=[p[2] for p in paths]))
        cuts = sorted(set(t for times,_,_ in paths for t in times))
        for a,b in zip(cuts,cuts[1:]):
            count = ceil((b-a)/max_step_s)
            left = a
            for i in range(1,count+1):
                right = b if i == count else a+(b-a)*i/count
                span = (start+right)-clock
                if span <= 8*ulp(start+right):
                    if b-a > 8*ulp(start+right):
                        raise ValueError("unresolved valve sampling clock")
                    continue
                f = [float(np.interp(.5*(left+right),t,y)) for t,y,_ in paths]
                commands.append(dict(cmd,duration_s=span,conductance_fraction=f))
                cmd.pop("admit_m3",None)
                clock += span
                left = right
        start += dt
    return dict(case,manifold=dict(manifold,commands=commands)), ledger


def solve(**job):
    case, ledger = compile_case(**job)
    result = parallel_cycle.solve(**case)
    result["valve_schedule"] = ledger
    result["aperture_commands"] = case["manifold"]["commands"]
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case",type=argparse.FileType("r"))
    print(json.dumps(solve(**json.load(parser.parse_args().case)),allow_nan=False))
