"""Cover common relative delays under multitone contact calibration."""
from cmath import exp
from math import pi

from .fin_contact import _line, _side, solve as single
from .fin_loaded import _array, _positive


def _tone(*, frequency_Hz, ac_ratio):
    real, imag, radius = _array(ac_ratio).tolist()
    return _positive(frequency_Hz), complex(real,imag), _positive(radius, zero=True)


def _transfer(omega, b, g, bead, wire, side, t):
    ratio = 1+(b*_line(omega*wire/b,side)+1j*omega*bead)/g
    return exp(1j*omega*t)*ratio


def _trial(tones, leads, dc, times, sides, *, delay_s, contact_W_K, lead_W_K,
           lead_capacity_J_K, bead_capacity_J_K, lead_side_W_K=0.):
    b, g, bead = map(_positive, (lead_W_K, contact_W_K, bead_capacity_J_K))
    wire = _positive(lead_capacity_J_K, zero=True)
    t, = _array([delay_s]).tolist()
    if not leads[0]<=b<=leads[1] or not times[0]<=t<=times[1]:
        raise ValueError("trial outside conductance or delay bounds")
    side = _positive(lead_side_W_K,zero=True)/b
    if not sides[0]<=side<=sides[1]:
        raise ValueError("trial outside lateral loss interval")
    offsets = []
    for f, reading, radius in tones:
        omega = 2*pi*f
        offsets.append(radius-abs(_transfer(omega,b,g,bead,wire,side,t)-reading))
    static = 1+b*_line(0.,side).real/g
    ok = dc[0]<=static<=dc[1] and min(offsets)>=0
    return dict(matches=ok, dc_ratio=static, disk_slack=offsets)


def solve(*, lead_W_K, dc_ratio, delay_s, tones, resolution_s, trial=None,
          side_ratio=None, side_cells=1):
    """Recorded ratios rotate by +2π f delay. Search all delay branches."""
    leads, dc, times = [_array(x).tolist() for x in (lead_W_K, dc_ratio, delay_s)]
    if (not all(len(x)==2 and x[0]<=x[1] for x in (leads,dc,times)) or
            leads[0]<=0 or dc[0]<=1 or not isinstance(tones,list) or not tones):
        raise ValueError("need positive lead, DC above one, ordered delay and at least one tone")
    data = [_tone(**row) for row in tones]
    width = _positive(resolution_s)
    a,b = sides = _side(side_ratio)
    if type(side_cells) is not int or side_cells<1:
        raise ValueError("need a positive integer number of lateral loss cells")
    result = dict(contact_W_K=[leads[0]*_line(0.,a).real/(dc[1]-1),
                               leads[1]*_line(0.,b).real/(dc[0]-1)])
    if trial is not None:
        result["trial"] = _trial(data,leads,dc,times,sides,**trial)

    def cover(lo, hi, side):
        mid = (lo+hi)/2
        bounds = {}
        for f, reading, radius in data:
            z = reading*exp(-2j*pi*f*mid)
            # Unit b gives both capacity-to-conductance ratios directly.
            row = single(lead_W_K=[1.,1.], dc_ratio=dc, frequency_Hz=f,
                         ac_ratio=[z.real,z.imag,radius], relative_clock_s=max(mid-lo,hi-mid),
                         side_ratio=side)
            if row["status"] != "outer_bounds":
                return None
            for key in ("lead_capacity_J_K", "bead_capacity_J_K"):
                a,b = row[key]
                left,right = bounds.get(key,(a,b))
                bounds[key] = max(left,a), min(right,b)
                if bounds[key][0] > bounds[key][1]:
                    return None
        return {key:[leads[0]*a,leads[1]*b] for key,(a,b) in bounds.items()}

    cuts = [a+(b-a)*j/side_cells for j in range(side_cells)] + [b]
    cells = list(zip(cuts,cuts[1:]))
    pending = [times]
    branches = []
    count = 0
    while pending:
        lo, hi = pending.pop()
        if hi-lo > width:
            if cover(lo,hi,sides) is None:
                continue
            mid = (lo+hi)/2
            if not lo < mid < hi:
                raise ArithmeticError("delay resolution below machine spacing")
            pending.extend([(mid,hi),(lo,mid)])
            continue
        bounds = {}
        for cell in cells:
            part = cover(lo,hi,cell)
            if part is not None:
                if side_ratio is not None:
                    part["side_ratio"] = cell
                for key, (x,y) in part.items():
                    old = bounds.get(key,(x,y))
                    bounds[key] = [min(x,old[0]), max(y,old[1])]
        if not bounds:
            continue
        count += 1
        if not branches or branches[-1]["delay_s"][1] < lo:
            branches.append(dict(delay_s=[lo,hi], **bounds))
        else:
            branch = branches[-1]
            branch["delay_s"][1] = hi
            for key, (x,y) in bounds.items():
                old = branch[key]
                branch[key] = [min(x,old[0]), max(y,old[1])]
    return dict(result, branches=branches, retained_cells=count)
