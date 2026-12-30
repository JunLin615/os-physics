"""Recover calibration ratio disks from asynchronous rectangular averages."""
from math import pi

import numpy as np

from .fin_delay import solve as delay, _transfer
from .fin_loaded import _array, _positive


def _samples(f, rows):
    if not isinstance(rows, list) or len(rows)<3:
        raise ValueError("supply at least three observations per channel")
    start, end, y, error, timing = np.stack([_array(row) for row in rows]).T
    if min(end-start)<0 or min(error)<0 or min(timing)<0:
        raise ValueError("use ordered exposure edges and nonnegative error and timing radii")
    cycles = f*(end-start)
    gain = np.sinc(cycles)
    # Integral numbers of periods have exactly zero harmonic response.
    gain[(cycles>0)&(cycles==np.rint(cycles))] = 0.
    phase = np.exp(1j*pi*f*(start+end))*gain
    return phase, y, error, timing, gain


def _project(f, rows, extra=0.):
    phase, y, error, timing, gain = _samples(f,rows)
    A = np.column_stack([np.ones_like(y),phase.real,-phase.imag])
    u, values, vt = np.linalg.svd(A,full_matrices=False)
    if values[-1] <= values[0]*max(A.shape)*np.finfo(float).eps:
        return dict(status="unresolved_rank")
    inv = (vt.T/values)@u.T
    dc, real, imag = inv@y
    z = complex(real,imag)
    coefficients = np.hypot(inv[1],inv[2])
    chord = 2*abs(gain)*np.sin(pi*np.minimum(.5,f*timing))
    chord += extra
    factor = coefficients@chord
    if factor>=1:
        return dict(status="unresolved_timing", feedback=float(factor))
    # If nominal P solves the projected data and P* is admissible,
    # |P-P*| <= sum |column|*error + factor*(|P|+|P-P*|).
    radius = (coefficients@error+factor*abs(z))/(1-factor)
    residual = y-A@[dc,real,imag]
    limit = error+chord*(abs(z)+radius)
    bound = limit + abs(inv[0])@limit + abs(gain)*radius
    return dict(status="outer_bound", dc_K=float(dc), dc_radius_K=float(abs(inv[0])@limit),
                phasor_K=[z.real,z.imag,float(radius)], feedback=float(factor),
                max_residual_excess_K=float(max(abs(residual)-bound)))


def _ratio(*, frequency_Hz, span, bead):
    f = _positive(frequency_Hz)
    a,b = _project(f,span),_project(f,bead)
    result = dict(frequency_Hz=f,span=a,bead=b)
    if any(item["status"]!="outer_bound" for item in (a,b)):
        return dict(result,status="unresolved_projection")
    x,y,r = a["phasor_K"]
    p,q,s = b["phasor_K"]
    A,B = complex(x,y),complex(p,q)
    if abs(B)<=s:
        return dict(result,status="unresolved_denominator")
    centre = A/B
    radius = (r+s*abs(centre))/(abs(B)-s)
    return dict(result,status="outer_bound",ac_ratio=[centre.real,centre.imag,radius])


def _arc(z, angle):
    # Distance to the nearest maximum/minimum over the allowed phase arc.
    a = abs(np.angle(z))
    return (-abs(z)*np.cos(np.maximum(0., pi-a-angle)),
            abs(z)*np.cos(np.maximum(0., a-angle)))


def _raw(run, report, trial, extra=0.):
    from scipy.optimize import linprog

    f = report["frequency_Hz"]
    b = trial["lead_W_K"]
    ratio = _transfer(2*pi*f,b,trial["contact_W_K"],trial["bead_capacity_J_K"],
                      trial["lead_capacity_J_K"],trial.get("lead_side_W_K",0.)/b,
                      trial["delay_s"])
    parts = []
    for key, scale in (("span",ratio),("bead",1.)):
        phase,y,error,timing,_ = _samples(f,run[key])
        angle = np.minimum(pi,2*pi*f*timing)
        x,v,r = report[key]["phasor_K"]
        z = phase*complex(x,v)
        low,high = _arc(z,angle)
        # Range of the shifted-minus-nominal signal, inflated for P uncertainty.
        d = error+2*abs(phase)*np.sin(angle/2)*r
        if key=="bead":
            d += extra*(abs(complex(x,v))+r)
        parts.append((phase*scale,y,error,angle,y-d-high+z.real,y+d-low+z.real))
    phase,y,error,angle,lower,upper = map(np.concatenate,zip(*parts))
    span = np.arange(len(y))<len(run["span"])
    A = np.column_stack([span,~span,phase.real,-phase.imag])
    # Minimize uniform excess over the outer strips, with two independent DCs.
    M = np.vstack([A,-A])
    rhs = np.r_[upper,-lower]
    fit = linprog([0.,0.,0.,0.,1.],np.column_stack([M,-np.ones(len(rhs))]),rhs,
                  bounds=(None,None),method="highs")
    if not fit.success:
        return dict(status="unresolved_solver")
    dc1,dc2,x,v,gap = fit.x.tolist()
    low,high = _arc(phase*complex(x,v),angle)
    diff = y-np.where(span,dc1,dc2)
    slack = error-np.maximum(diff-high,low-diff)
    # A nonnegative combination of rows gives an independent lower bound
    # even when the numerical dual weights do not exactly annihilate M.
    w = np.maximum(0.,-fit.ineqlin.marginals)
    if not w.sum():
        return dict(status="unresolved_solver")
    w /= w.sum()
    u,vv,h,k = w@M
    a,c = report["span"],report["bead"]
    p,q,r = c["phasor_K"]
    floor = (u*a["dc_K"]+vv*c["dc_K"]+h*p+k*q-w@rhs
             -abs(u)*a["dc_radius_K"]-abs(vv)*c["dc_radius_K"]-np.hypot(h,k)*r)
    # Leave cancellation at the scale of the input DCs undecided.
    guard = len(rhs)*np.finfo(float).eps*max(abs(rhs))
    status = "witness" if min(slack)>guard else ("excluded" if floor>guard else "unresolved")
    return dict(status=status,outer_excess_K=gap,exclusion_floor_K=float(floor),span_dc_K=dc1,bead_dc_K=dc2,
                bead_phasor_K=[x,v],span_slack_K=slack[span].tolist(),
                bead_slack_K=slack[~span].tolist())


def _clock_run(run, rate, width, offset):
    """Scale both edges and timing errors. Bound the remaining clock cell."""
    f = _positive(run["frequency_Hz"])
    rows = np.stack([_array(row) for row in run["bead"]])
    a,b,_,_,t = rows.T
    # At any point u of the actual shifted exposure the miss is bounded
    # by offset+width*|u|. Do not apply the central sinc gain to this term.
    miss = offset+width*(np.maximum(abs(a),abs(b))+t)
    extra = 2*np.sin(pi*np.minimum(.5,f*miss))
    rows[:,[0,1,4]] *= rate
    adjusted = dict(run,bead=rows.tolist())
    report = dict(frequency_Hz=f,span=_project(f,run["span"]),
                  bead=_project(f,adjusted["bead"],extra))
    return adjusted,report,extra


def _clock(runs, *, contact_W_K, lead_W_K, bead_capacity_J_K, lead_capacity_J_K,
           delay_s, rate_ppm, resolution_s, resolution_ppm, lead_side_W_K=0.):
    """Conditional AC cover for independently known material parameters."""
    base = dict(contact_W_K=_positive(contact_W_K),lead_W_K=_positive(lead_W_K),
                bead_capacity_J_K=_positive(bead_capacity_J_K),
                lead_capacity_J_K=_positive(lead_capacity_J_K,zero=True),
                lead_side_W_K=_positive(lead_side_W_K,zero=True))
    a,b = _array(delay_s).tolist()
    u,v = _array(rate_ppm).tolist()
    if a>b or u>v or u<=-1e6:
        raise ValueError("use ordered clock intervals with positive rate")
    dt,dr = map(_positive,(resolution_s,resolution_ppm))
    pending = [(a,b,u,v)]
    cells = []
    visited = 0
    while pending:
        a,b,u,v = pending.pop()
        visited += 1
        delay_mid,ppm = (a+b)/2,(u+v)/2
        trial = dict(base,delay_s=delay_mid)
        status = "witness"
        for run in runs:
            data,row,extra = _clock_run(run,1+ppm*1e-6,max(ppm-u,v-ppm)*1e-6,
                                        max(delay_mid-a,b-delay_mid))
            if any(row[k]["status"]!="outer_bound" for k in ("span","bead")):
                status = "unresolved"
                continue
            result = _raw(data,row,trial,extra)
            if result["status"]=="excluded":
                status = "excluded"
                break
            if result["status"]!="witness":
                status = "unresolved"
        if status=="excluded":
            continue
        if b-a<=dt and v-u<=dr:
            cells.append(dict(delay_s=[a,b],rate_ppm=[u,v],midpoint=status))
        elif (b-a)/dt >= (v-u)/dr:
            if not a<delay_mid<b:
                raise ArithmeticError("delay resolution below machine spacing")
            pending.extend([(delay_mid,b,u,v),(a,delay_mid,u,v)])
        else:
            if not u<ppm<v:
                raise ArithmeticError("rate resolution below machine spacing")
            pending.extend([(a,b,ppm,v),(a,b,u,ppm)])
    return dict(cells=cells,visited=visited)


def solve(*, runs, calibration=None, check_raw=False, clock_cover=None):
    """Use [start_s,end_s,mean_K,error_K,timing_s] per exposure."""
    if not isinstance(runs,list) or not runs:
        raise ValueError("supply at least one single-tone run")
    if type(check_raw) is not bool or (check_raw and not (calibration or {}).get("trial")):
        raise ValueError("check_raw needs a trial calibration")
    reports = [_ratio(**run) for run in runs]
    result = dict(runs=reports)
    if clock_cover is not None:
        result["clock_cover"] = _clock(runs,**clock_cover)
    if calibration is not None:
        if not all("ac_ratio" in row for row in reports):
            result["calibration"] = dict(status="unresolved_inputs")
        else:
            tones = [dict(frequency_Hz=row["frequency_Hz"],ac_ratio=row["ac_ratio"])
                     for row in reports]
            result["calibration"] = delay(**calibration,tones=tones)
            if check_raw:
                result["raw_trial"] = [_raw(run,row,calibration["trial"])
                                       for run,row in zip(runs,reports)]
    return result
