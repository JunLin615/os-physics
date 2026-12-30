"""Cover common relative delays under multitone contact calibration."""
from cmath import exp
from math import pi

from .fin_contact import _line, solve as single
from .fin_loaded import _array, _positive


def _tone(*, frequency_Hz, ac_ratio):
    real, imag, radius = _array(ac_ratio).tolist()
    return _positive(frequency_Hz), complex(real,imag), _positive(radius, zero=True)


def _trial(tones, leads, dc, times, *, delay_s, contact_W_K, lead_W_K,
           lead_capacity_J_K, bead_capacity_J_K):
    b, g, bead = map(_positive, (lead_W_K, contact_W_K, bead_capacity_J_K))
    wire = _positive(lead_capacity_J_K, zero=True)
    t, = _array([delay_s]).tolist()
    if not leads[0]<=b<=leads[1] or not times[0]<=t<=times[1]:
        raise ValueError("trial outside conductance or delay bounds")
    offsets = []
    for f, reading, radius in tones:
        omega = 2*pi*f
        ratio = 1+(b*_line(omega*wire/b)+1j*omega*bead)/g
        offsets.append(radius-abs(exp(1j*omega*t)*ratio-reading))
    ok = dc[0]<=1+b/g<=dc[1] and min(offsets)>=0
    return dict(matches=ok, dc_ratio=1+b/g, disk_slack=offsets)


def solve(*, lead_W_K, dc_ratio, delay_s, tones, resolution_s, trial=None):
    """Recorded ratios rotate by +2π f delay. Search all delay branches."""
    leads, dc, times = [_array(x).tolist() for x in (lead_W_K, dc_ratio, delay_s)]
    if (not all(len(x)==2 and x[0]<=x[1] for x in (leads,dc,times)) or
            leads[0]<=0 or dc[0]<=1 or not isinstance(tones,list) or not tones):
        raise ValueError("need positive lead, DC above one, ordered delay and at least one tone")
    data = [_tone(**row) for row in tones]
    width = _positive(resolution_s)
    result = dict(contact_W_K=[leads[0]/(dc[1]-1), leads[1]/(dc[0]-1)])
    if trial is not None:
        result["trial"] = _trial(data,leads,dc,times,**trial)

    def cover(lo, hi):
        mid = (lo+hi)/2
        bounds = {}
        for f, reading, radius in data:
            z = reading*exp(-2j*pi*f*mid)
            # Unit b gives both capacity-to-conductance ratios directly.
            row = single(lead_W_K=[1.,1.], dc_ratio=dc, frequency_Hz=f,
                         ac_ratio=[z.real,z.imag,radius], relative_clock_s=max(mid-lo,hi-mid))
            if row["status"] != "outer_bounds":
                return None
            for key in ("lead_capacity_J_K", "bead_capacity_J_K"):
                a,b = row[key]
                left,right = bounds.get(key,(a,b))
                bounds[key] = max(left,a), min(right,b)
                if bounds[key][0] > bounds[key][1]:
                    return None
        return {key:[leads[0]*a,leads[1]*b] for key,(a,b) in bounds.items()}

    pending = [times]
    branches = []
    count = 0
    while pending:
        lo, hi = pending.pop()
        bounds = cover(lo,hi)
        if bounds is None:
            continue
        if hi-lo > width:
            mid = (lo+hi)/2
            if not lo < mid < hi:
                raise ArithmeticError("delay resolution below machine spacing")
            pending.extend([(mid,hi),(lo,mid)])
            continue
        count += 1
        if not branches or branches[-1]["delay_s"][1] < lo:
            branches.append(dict(delay_s=[lo,hi], **bounds))
        else:
            branch = branches[-1]
            branch["delay_s"][1] = hi
            for key, (a,b) in bounds.items():
                old = branch[key]
                branch[key] = [min(a,old[0]), max(b,old[1])]
    return dict(result, branches=branches, retained_cells=count)
