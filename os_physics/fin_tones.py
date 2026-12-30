"""Recover calibration ratio disks from asynchronous rectangular averages."""
from math import pi

import numpy as np

from .fin_delay import solve as delay
from .fin_loaded import _array, _positive


def _project(f, rows):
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
    A = np.column_stack([np.ones_like(y),phase.real,-phase.imag])
    u, values, vt = np.linalg.svd(A,full_matrices=False)
    if values[-1] <= values[0]*max(A.shape)*np.finfo(float).eps:
        return dict(status="unresolved_rank")
    inv = (vt.T/values)@u.T
    dc, real, imag = inv@y
    z = complex(real,imag)
    coefficients = np.hypot(inv[1],inv[2])
    chord = 2*abs(gain)*np.sin(pi*np.minimum(.5,f*timing))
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


def solve(*, runs, calibration=None):
    """Use [start_s,end_s,mean_K,error_K,timing_s] per exposure."""
    if not isinstance(runs,list) or not runs:
        raise ValueError("supply at least one single-tone run")
    reports = [_ratio(**run) for run in runs]
    result = dict(runs=reports)
    if calibration is not None:
        if not all("ac_ratio" in row for row in reports):
            result["calibration"] = dict(status="unresolved_inputs")
        else:
            tones = [dict(frequency_Hz=row["frequency_Hz"],ac_ratio=row["ac_ratio"])
                     for row in reports]
            result["calibration"] = delay(**calibration,tones=tones)
    return result
