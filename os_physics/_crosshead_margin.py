"""Exact sign margin on a proposed contact set for the stored binary inputs."""
from fractions import Fraction as F
import math


def margin(head, free, forces, modes):
    if not isinstance(modes, dict) or not modes:
        raise ValueError("name at least one free overlap perturbation")
    n = len(free)
    for name, values in modes.items():
        if (not isinstance(name, str) or not name.strip()
                or not isinstance(values, list) or len(values) != n
                or not all(type(t) in (float,int) and math.isfinite(t) for t in values)):
            raise ValueError("give one signed overlap increment per stop and mode")
    x = [F(float(t)) for t in head.x]
    k = [F(float(t)) if f > 0 else F(0) for t,f in zip(head.k,forces)]
    a = F(head.support)+sum(k)
    b = sum(i*j for i,j in zip(k,x))
    c = F(head.torsion)+sum(i*j*j for i,j in zip(k,x))
    det = a*c-b*b

    def signed(values):
        rhs = [i*t for i,t in zip(k,values)]
        load = sum(rhs)
        moment = sum(i*j for i,j in zip(rhs,x))
        shift = (c*load-b*moment)/det
        tilt = (a*moment-b*load)/det
        return [(v-shift-z*tilt)*(1 if spring else -1)
                for v,z,spring in zip(values,x,k)]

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
