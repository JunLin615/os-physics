"""Propagate feasible acquisition histories through loaded fin gate contrasts."""
from functools import lru_cache
from math import isfinite

import numpy as np

from .fin_flag import solve as schedule
from .fin_gate import _calibration, _change, solve as gates
from .fin_impedance import _geometry, _impedance
from .fin_loaded import _array, _powers


def _sources(power, bead_power, count):
    sources = {0:power}
    drives = _powers(bead_power,count,len(power))
    if drives is not None:
        sources.update({j+2:row.tolist() for j,row in enumerate(drives) if row.any()})
    return sources


def solve(*, timer, rod, times_us, power_W, terms, partitions=1, nodes=18,
          bead_power_W=None):
    """Use [row, bead, start offset us, gate width us, weight] per contrast term."""
    if type(partitions) is not int or partitions < 1:
        raise ValueError("choose a positive number of time partitions")
    if "bead_power_W" in rod:
        raise ValueError("supply bead_power_W alongside power_W outside rod")
    history = schedule(**timer)
    if not history["feasible"]:
        return dict(feasible=False)
    rows = len(history["earliest"]["ticks"])
    beads = len(rod["probes"])
    power = _array(power_W).tolist()
    if (not power or not isinstance(times_us,list) or len(times_us) != len(power)+1
            or any(type(t) is not int for t in times_us)
            or any(l>=r for l,r in zip(times_us,times_us[1:]))):
        raise ValueError("supply increasing integer microseconds and one power per interval")
    sources = _sources(power,bead_power_W,beads)
    jumps = [(port,t,b-a) for port,row in sources.items()
             for t,a,b in zip(times_us,[0.]+row,row+[0.]) if a!=b]
    if not isinstance(terms,list) or not terms:
        raise ValueError("supply contrast terms")
    for i,j,offset,width,w in terms:
        if (any(type(t) is not int for t in (i,j,offset,width)) or
                not 0 <= i < rows or not 0 <= j < beads or width <= 0
                or type(w) not in (int,float) or not isfinite(w)):
            raise ValueError("check row and bead indices, offset, positive width and weight")
    rod = dict(rod)
    ranges = rod.pop("probe_ranges",None)
    material = rod.pop("rod_ranges",None)
    if material is not None and ranges is None:
        ranges = [{} for _ in range(beads)]
    if ranges is not None:
        geometry = _geometry(**rod)
        dc = _impedance(0., *geometry).real.diagonal()
        calibration = {port:_calibration(geometry,rod["probes"],ranges,dc,port,material)
                       for port in sources}
    # A unit step remains on through every requested gate.
    @lru_cache(None)
    def step(age, width, port=0):
        l,r = age/1e6, (age+width)/1e6
        unit = [[float(j+2==port)] for j in range(beads)] if port else None
        return gates(**rod, times_s=[0.,max(1.,r)], power_W=[float(port==0)],bead_power_W=unit,
                     windows_s=[[l,r]], nodes=nodes)["windows"][0]

    if not jumps:
        step(0, 1)  # Validate the physical model even without excitation.

    def bounds(early, late):
        lo = hi = 0.
        lower, upper = {}, {}
        for i,j,offset,width,w in terms:
            for port,t,change in jumps:
                a = step(early[i]+offset-t,width,port)
                b = step(late[i]+offset-t,width,port)
                left = a["mean_K"][j]-a["inversion_bound_K"][j]
                right = b["mean_K"][j]+b["inversion_bound_K"][j]
                if left > right:
                    raise ArithmeticError("step monotonicity unresolved at current precision")
                factor = w*change
                lo += factor*(left if factor>=0 else right)
                hi += factor*(right if factor>=0 else left)
                if ranges is not None:
                    x,y = (early,late) if factor>=0 else (late,early)
                    for edges,path in ((lower,x),(upper,y)):
                        start = path[i]+offset-t
                        for age,sign in ((start,-1),(start+width,1)):
                            if age>0:
                                value = edges.setdefault(port,{}).setdefault(age/1e6,np.zeros(beads))
                                value[j] += sign*factor*1e6/width
        if ranges is not None:
            for port,model in calibration.items():
                lo -= _change(lower.get(port,{}),nodes,*model,port).sum()
                hi += _change(upper.get(port,{}),nodes,*model,port).sum()
        return [float(lo),float(hi)]

    initial = timer.get("readings_us") or [None]*rows
    leaves = [(initial,history)]
    for _ in range(partitions-1):
        span, k, i = max((h["latest"]["read_us"][i]-h["earliest"]["read_us"][i], k, i)
                         for k,(_,h) in enumerate(leaves) for i,*_ in terms)
        if span == 0:
            break
        checks, h = leaves.pop(k)
        start = h["earliest"]["read_us"][i]
        cut = start+span//2
        for restrict in ([start,cut], [cut+1,start+span]):
            updated = checks.copy()
            updated[i] = restrict
            child = schedule(**dict(timer, readings_us=updated))
            if not child["feasible"]:
                raise ArithmeticError("lost a feasible endpoint while splitting a read")
            leaves.append((updated,child))

    cover, witnesses = [], []
    for _, h in leaves:
        first, last = h["earliest"], h["latest"]
        cover.append(bounds(first["read_us"],last["read_us"]))
        for path in (first,last):
            witnesses.append(dict(path, contrast_K=bounds(path["read_us"],path["read_us"])))
    return dict(feasible=True, partitions=len(leaves),
                outer_K=[min(a for a,b in cover), max(b for a,b in cover)],
                low=min(witnesses,key=lambda v:v["contrast_K"][1]),
                high=max(witnesses,key=lambda v:v["contrast_K"][0]))
