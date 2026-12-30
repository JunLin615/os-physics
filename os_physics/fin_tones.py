"""Recover calibration ratio disks from asynchronous rectangular averages."""
from math import pi

import numpy as np

from .fin_contact import _line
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


def _trial_ratio(f,trial):
    b = trial["lead_W_K"]
    return _transfer(2*pi*f,b,trial["contact_W_K"],trial["bead_capacity_J_K"],
                      trial["lead_capacity_J_K"],trial.get("lead_side_W_K",0.)/b,
                      trial["delay_s"])


def _raw(run, report, ratio, extra=0., spread=0., gain_radius=0.):
    from scipy.optimize import linprog

    f = report["frequency_Hz"]
    parts = []
    p,q,s = report["bead"]["phasor_K"]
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
        else:
            d += gain_radius*abs(phase*ratio)*s
            d += abs(phase)*spread*(abs(complex(p,q))+s)
        parts.append((phase*scale,y,error,angle,y-d-high+z.real,y+d-low+z.real))
    phase,y,error,angle,lower,upper = map(np.concatenate,zip(*parts))
    span = np.arange(len(y))<len(run["span"])
    A = np.column_stack([span,~span,phase.real,-phase.imag])
    # Minimize uniform excess over the outer strips, with two independent DCs.
    M = np.vstack([A,-A])
    rhs = np.r_[upper,-lower]
    design = np.column_stack([M,-np.ones(len(rhs))])
    bounds = [(None,None)]*5
    if gain_radius:
        # Linearize only the gain times phasor correction. The strip
        # includes the omitted product of the two error radii.
        gain = np.where(span,(phase*complex(p,q)).real,0.)
        column = np.r_[gain,-gain]
        design = np.column_stack([design,column])
        bounds.append((-gain_radius,gain_radius))
    fit = linprog([0.,0.,0.,0.,1.]+([0.] if gain_radius else []),design,rhs,
                  bounds=bounds,method="highs")
    if not fit.success:
        return dict(status="unresolved_solver")
    dc1,dc2,x,v,gap = fit.x[:5].tolist()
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
    if gain_radius:
        floor -= abs(w@column)*gain_radius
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


def _properties(*, contact_W_K, lead_W_K, bead_capacity_J_K, lead_capacity_J_K,
                lead_side_W_K=0.):
    return dict(contact_W_K=_positive(contact_W_K),lead_W_K=_positive(lead_W_K),
                bead_capacity_J_K=_positive(bead_capacity_J_K),
                lead_capacity_J_K=_positive(lead_capacity_J_K,zero=True),
                lead_side_W_K=_positive(lead_side_W_K,zero=True))


def _spread(omega, centre, slope, width, min_contact):
    """Bound S/B on one affine material segment, preserving common scale."""
    if not width:
        return 0.
    b,g = centre["lead_W_K"],centre["contact_W_K"]
    db,dg = slope["lead_W_K"],slope["contact_W_K"]
    z = (centre["lead_side_W_K"]+1j*omega*centre["lead_capacity_J_K"])/b
    dz = slope["lead_side_W_K"]+1j*omega*slope["lead_capacity_J_K"]-z*db
    line = _line(z.imag,z.real)
    value = (b*line+1j*omega*centre["bead_capacity_J_K"])/g
    change = db*line+1j*omega*slope["bead_capacity_J_K"]-dg*value
    # b_new |F(z_new)-F(z)| <= width |dz|/3 in the right half plane.
    return width*(abs(change)+abs(dz)/3)/min_contact


def _clock(runs, *, delay_s, rate_ppm, resolution_s, resolution_ppm,
           material_path=None, **properties):
    """Joint AC cover over a shared clock and an optional material segment."""
    base = end = _properties(**properties)
    limit,ds = 0.,1.
    if material_path is not None:
        end = _properties(**dict(base,**material_path["end"]))
        limit,ds = 1.,_positive(material_path["resolution"])
    slope = {k:end[k]-x for k,x in base.items()}

    def disk(index,f,mid,radii,box):
        s = mid[2]
        trial = {k:(1-s)*x+s*end[k] for k,x in base.items()}
        trial["delay_s"] = mid[0]
        min_g = min((1-h)*base["contact_W_K"]+h*end["contact_W_K"] for h in box[2])
        return _trial_ratio(f,trial),_spread(2*pi*f,trial,slope,radii[2],min_g)

    return _cover(runs,disk,delay_s,rate_ppm,resolution_s,resolution_ppm,
                  "fraction" if material_path is not None else None,(0.,limit),ds)


def _material_cell(rod, intervals=None):
    """Walk validated inputs in the same order for extraction and replacement."""
    pairs = iter(intervals) if intervals is not None else None
    collected = []

    def update(source, ranges):
        target, bounds = dict(source), {}
        for key, value in ranges.items():
            if key=="lead_sections":
                sections = [update(section,r) for section,r in zip(source[key],value)]
                target[key],bounds[key] = map(list,zip(*sections))
            else:
                a,b = _array(value).tolist() if pairs is None else next(pairs)
                collected.append((a,b))
                target[key] = a+(b-a)/2
                bounds[key] = [a,b]
        return target,bounds

    model,box = update(rod,rod.get("rod_ranges") or {})
    model["rod_ranges"] = box
    ranges = rod.get("probe_ranges") or [{} for _ in rod["probes"]]
    rows = [update(probe,r) for probe,r in zip(rod["probes"],ranges)]
    model["probes"],model["probe_ranges"] = map(list,zip(*rows))
    return model,tuple(collected)


def _filter_axes(count, gain_min, *, span_s, bead_s, resolution_s, drift=None):
    """Shared baseline time constants with optional run-to-run drift."""
    step = _positive(resolution_s)
    axes = []
    for key,pair in (("span_s",span_s),("bead_s",bead_s)):
        lo,hi = _array(pair).tolist()
        if not 0<=lo<=hi:
            raise ValueError("use ordered nonnegative filter time constants")
        axes.append((key,(lo,hi),step))
    if drift is None:
        return axes,None
    minima = [gain_min,axes[0][1][0],axes[1][1][0]]
    axis,slopes = _drift_axis(count,minima,**drift)
    return axes+[axis],slopes


def _drift_axis(count, minima, *, progress, changes, amount, resolution):
    """One shared calibration trend, held constant during each run."""
    fractions = _array(progress)
    delta = _array(changes)
    a,b = _array(amount).tolist()
    if len(fractions)!=count or min(fractions)<0 or max(fractions)>1:
        raise ValueError("give one calibration progress in [0,1] per run")
    if len(delta)!=3 or a>b:
        raise ValueError("give gain, span and bead changes and an ordered drift interval")
    slopes = fractions[:,None]*delta
    lower = minima + np.minimum(slopes*a,slopes*b)
    if np.any(lower[:,0]<=0) or np.any(lower[:,1:]<0):
        raise ValueError("drift must preserve positive gain and nonnegative filter times")
    return ("amount",(a,b),_positive(resolution)),slopes


def _filter_disk(f, mid, radii, span_min):
    omega = 2*pi*f
    span,bead = mid
    ds,db = radii
    ratio = (1+1j*omega*bead)/(1+1j*omega*span)
    # Subtract R0 times the new denominator from the new numerator.
    spread = omega*(db+abs(ratio)*ds)/np.hypot(1.,omega*span_min)
    return ratio,spread


def _loaded(runs, *, rod, channels, gain_ratio, resolution_gain, delay_s, rate_ppm,
            resolution_s, resolution_ppm, material_resolution=None, filters=None):
    """Left-driven fin with matched steady tones, independent channel DCs."""
    from .fin_impedance import solve as impedance

    if (not isinstance(channels,list) or len(channels)!=2 or channels[0]==channels[1]
            or any(type(i) is not int or not 0<=i<len(rod["probes"]) for i in channels)):
        raise ValueError("choose two distinct zero-based bead indices for span and bead rows")
    lo,hi = _array(gain_ratio).tolist()
    if not 0<lo<=hi:
        raise ValueError("need a positive ordered gain ratio")
    axes,slopes = ([],None) if filters is None else _filter_axes(len(runs),lo,**filters)
    ratio_ports = [channels[0]+2,channels[1]+2,0]
    frequencies = [run["frequency_Hz"] for run in runs]

    def transfer(model):
        return impedance(**model,frequency_Hz=frequencies,
                         response_ratio=ratio_ports)["response_ratio"]

    def clocks(disks, coarse=False):
        def disk(index,f,mid,radii,box):
            if disks[index] is None:
                return None
            x,y,r = disks[index]
            ratio = complex(x,y)
            gain,dg,gmax = mid[2],radii[2],box[2][1]
            if axes:
                times,dt,minimum = mid[3:5],radii[3:5],box[3][0]
                if slopes is not None:
                    slope = slopes[index]
                    # Enclose the affine image of this one shared drift cell.
                    gain += slope[0]*mid[5]
                    dg += abs(slope[0])*radii[5]
                    gmax = gain+dg
                    times = times+slope[1:]*mid[5]
                    dt = dt+abs(slope[1:])*radii[5]
                    minimum = max(0.,times[0]-dt[0])
                scale,width = _filter_disk(f,times,dt,minimum)
                r = abs(scale)*r+width*(abs(ratio)+r)
                ratio *= scale
            return ratio*gain*np.exp(2j*pi*f*mid[0]),r*gmax,dg/gain

        return _cover(runs,disk,delay_s,rate_ppm,resolution_s,resolution_ppm,
                      "gain_ratio",(lo,hi),_positive(resolution_gain),coarse=coarse,axes=axes)

    nominal = transfer(rod)
    if material_resolution is None:
        return dict(clocks(nominal),transfer_ratio=nominal)

    resolution = _positive(material_resolution)
    pending = [_material_cell(rod)[1]]
    visited = 0
    cells = []
    while pending:
        intervals = pending.pop()
        model,_ = _material_cell(rod,intervals)
        disks = transfer(model)
        widths = [(b-a)/a for a,b in intervals]
        split = max(widths,default=0.)>resolution
        # First test the whole gain and clock domain against the shared box.
        report = clocks(disks,coarse=split)
        visited += report["visited"]
        if not report["cells"]:
            continue
        if not split:
            cells.extend(dict(cell,rod_ranges=model["rod_ranges"],
                              probe_ranges=model["probe_ranges"],transfer_ratio=disks)
                         for cell in report["cells"])
            continue
        i = widths.index(max(widths))
        a,b = intervals[i]
        m = a+(b-a)/2
        if not a<m<b:
            raise ArithmeticError("material resolution below machine spacing")
        for pair in ((m,b),(a,m)):
            pending.append(intervals[:i]+(pair,)+intervals[i+1:])
    return dict(cells=cells,visited=visited,transfer_ratio=nominal)


def _cover(runs,disk,delay_s,rate_ppm,resolution_s,resolution_ppm,key,domain,ds,*,coarse=False,axes=()):
    a,b = _array(delay_s).tolist()
    u,v = _array(rate_ppm).tolist()
    if a>b or u>v or u<=-1e6:
        raise ValueError("use ordered clock intervals with positive rate")
    dt,dr = map(_positive,(resolution_s,resolution_ppm))
    pending = [((a,b),(u,v),domain,*(axis[1] for axis in axes))]
    steps = (dt,dr,ds,*(axis[2] for axis in axes))
    cells = []
    visited = 0
    while pending:
        box = pending.pop()
        visited += 1
        mid = [(x+y)/2 for x,y in box]
        radii = [max(m-x,y-m) for (x,y),m in zip(box,mid)]
        status = "witness"
        for index,run in enumerate(runs):
            bound = disk(index,run["frequency_Hz"],mid,radii,box)
            if bound is None:
                status = "unresolved"
                continue
            data,row,extra = _clock_run(run,1+mid[1]*1e-6,radii[1]*1e-6,radii[0])
            if any(row[k]["status"]!="outer_bound" for k in ("span","bead")):
                status = "unresolved"
                continue
            result = _raw(data,row,bound[0],extra,*bound[1:])
            if result["status"]=="excluded":
                status = "excluded"
                break
            if result["status"]!="witness":
                status = "unresolved"
        if status=="excluded":
            continue
        sizes = [(y-x)/step for (x,y),step in zip(box,steps)]
        if coarse or max(sizes)<=1:
            cell = dict(delay_s=list(box[0]),rate_ppm=list(box[1]),midpoint=status)
            if key is not None:
                cell[key] = list(box[2])
            if axes:
                cell["filters"] = {axis[0]:list(pair) for axis,pair in zip(axes,box[3:])}
            cells.append(cell)
            continue
        i = sizes.index(max(sizes))
        x,y = box[i]
        m = mid[i]
        if not x<m<y:
            raise ArithmeticError("clock or material resolution below machine spacing")
        for child in ((m,y),(x,m)):
            pending.append(box[:i]+(child,)+box[i+1:])
    return dict(cells=cells,visited=visited)


def solve(*, runs, calibration=None, check_raw=False, clock_cover=None, loaded_cover=None):
    """Use [start_s,end_s,mean_K,error_K,timing_s] per exposure."""
    if not isinstance(runs,list) or not runs:
        raise ValueError("supply at least one single-tone run")
    if type(check_raw) is not bool or (check_raw and not (calibration or {}).get("trial")):
        raise ValueError("check_raw needs a trial calibration")
    reports = [_ratio(**run) for run in runs]
    result = dict(runs=reports)
    if loaded_cover is not None:
        result["loaded_cover"] = _loaded(runs,**loaded_cover)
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
                result["raw_trial"] = [_raw(run,row,_trial_ratio(row["frequency_Hz"],calibration["trial"]))
                                       for run,row in zip(runs,reports)]
    return result
