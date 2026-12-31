"""Integrate independent hot-port pixel counters and calibrate differential drift."""
import argparse
import json
import hashlib
import math
from pathlib import Path

import numpy as np

from . import hot_etalon, port_cameras, project


def _lag(rate, incoming, dt, tau):
    """Exact mean counts and exit rate for exponentially delayed arrivals."""
    if not tau:
        return rate*dt, rate
    x = dt/tau
    fraction = -math.expm1(-x)
    old = tau*fraction
    new = dt-old if x >= .001 else dt*x*(.5+x*(-1/6+x*(1/24-x/120)))
    return old*incoming+new*rate, incoming*(1-fraction)+rate*fraction


def _read(signal, detector, duration):
    dark = duration*detector["dark_current_e_per_s"]
    noise = detector["read_noise_e"]
    well = detector["full_well_e"]
    variance = signal+dark+noise**2
    saturated = signal+dark >= well
    total = float(signal.sum())
    row = dict(signal_e=signal.tolist(),dark_e_per_pixel=dark,
               variance_e2=variance.tolist(),total_e=total,
               saturated_pixels=int(saturated.sum()),
               collected_e=np.minimum(signal+dark,well).tolist(),
               lost_e=float(np.maximum(signal+dark-well,0).sum()))
    if total <= 0 or saturated.any():
        return dict(row,status="saturated" if saturated.any() else "dark")
    xy = np.indices(signal.shape)[::-1].reshape(2,-1).T
    xy = (xy-(np.array(signal.shape[::-1])-1)/2)*detector["pixel_pitch_mm"]*1e-3
    centre = signal.ravel()@xy/total
    gradient = (xy-centre)/total
    cov = gradient.T@(variance.ravel()[:,None]*gradient)
    return dict(row,status="ok",centroid_m=centre.tolist(),covariance_m2=cov.tolist())


def _pose(spec, i, time):
    from scipy.spatial.transform import Rotation, Slerp

    poses = spec["poses"]
    a = poses[i]
    if i+1==len(poses):
        return a
    b = poses[i+1]
    f = (time-a["time_s"])/(b["time_s"]-a["time_s"])
    centre = (1-f)*np.asarray(a["center_uv_mm"])+f*np.asarray(b["center_uv_mm"])
    distance = sum(w*p.get("distance_m",spec["distance_m"]) for w,p in ((1-f,a),(f,b)))
    rotations = [p.get("rotation_rad",spec.get("rotation_rad",[0.,0.,0.])) for p in (a,b)]
    rotation = Slerp([0,1],Rotation.from_rotvec(rotations))(f).as_rotvec()
    return dict(center_uv_mm=centre.tolist(),distance_m=distance,rotation_rad=rotation.tolist())


def _response(table, rotation, shape):
    """Relative QE at the nominal port axis, after geometric projection."""
    if table is None:
        return 1.
    from scipy.spatial.transform import Rotation
    angle = np.arccos(np.clip(Rotation.from_rotvec(rotation).as_matrix()[2,2],-1,1))
    x = np.asarray(table["angle_rad"],float)
    y = np.asarray(table["relative_qe"],float)
    if (x.ndim!=1 or len(x)<2 or not np.isfinite(x).all() or x[0]!=0 or x[-1]>np.pi/2
            or np.any(np.diff(x)<=0) or angle>x[-1] or not np.all((y>=0)&(y<=1))
            or y.shape not in ((len(x),),(len(x),*shape))):
        raise ValueError("check angular coverage, increasing radians and pixel response")
    i = np.searchsorted(x,angle).clip(1,len(x)-1)
    f = (angle-x[i-1])/(x[i]-x[i-1])
    return (1-f)*y[i-1]+f*y[i]


def _arm(spec, gates, saved=None, emit=None):
    step = spec.get("motion_step_s")
    if step is not None and not 0<step<math.inf:
        raise ValueError("give a positive motion step")
    openings = [g[0] for g in gates]
    edges = [t for g in gates for t in g]
    detector = spec["detector"]
    tau = spec.get("tau_s",0.)
    if not 0<=tau<math.inf or any(not 0<=detector.get(k,-1)<math.inf for k in
            ("dark_current_e_per_s","read_noise_e")) or not 0<detector.get("full_well_e",0)<math.inf:
        raise ValueError("check delay, read noise, dark rate and well")
    knots = spec.get("poses",[])
    times = [p["time_s"] for p in knots]
    if times and (times[0]!=0 or any(not a<b<math.inf for a,b in zip(times,times[1:]))):
        raise ValueError("give increasing pose times starting at zero")
    counts = [0.]*len(gates)
    rate = 0.
    trace = []
    if saved is not None:
        rate = np.asarray(saved["rate"],float)
        counts = [np.asarray(c,float) for c in saved["counts"]]
        trace = list(saved["trace"])

    def add(start, stop, request, impedance, factor):
        nonlocal rate
        from bisect import bisect_right
        cuts = sorted({start,stop,*times[bisect_right(times,start):bisect_right(times,stop)],
                       *edges[bisect_right(edges,start):bisect_right(edges,stop)]})
        last = None
        for left,right in zip(cuts,cuts[1:]):
            i = bisect_right(times,left)-1
            moving = step is not None and 0<=i<len(times)-1
            parts = math.ceil((right-left)/step) if moving else 1
            j = bisect_right(openings,left)-1
            grid = np.linspace(left,right,parts+1)
            for a,b in zip(grid,grid[1:]):
                a,b = float(a),float(b)
                if b<=a:
                    raise ValueError("motion step below time resolution")
                if moving or last!=i:
                    t = (a+b)/2 if moving else a
                    pose = _pose(spec,i,t) if moving else knots[i] if knots else {}
                    det = dict(detector,exposure_s=b-a)
                    if knots:
                        det["center_uv_mm"] = pose["center_uv_mm"]
                    rot = pose.get("rotation_rad",spec.get("rotation_rad"))
                    image = port_cameras.capture(request,impedance,factor,
                        distance_m=pose.get("distance_m",spec["distance_m"]),
                        rotation_rad=rot,padding=spec["padding"],detector=det)
                    q = image["response"]["quantities"]["signal_electrons"]
                    if q["status"]!="MODELED":
                        raise ValueError("need modeled signal electrons and QE")
                    source = np.asarray(q["values"])/(b-a)
                    source *= _response(spec.get("angular"),[0,0,0] if rot is None else rot,source.shape)
                    if emit is None:
                        trace.append(dict(time_s=a,pose=i,source_e_s=float(source.sum()),
                                          pixel_W=image["response"]["totals"]["power_on_pixels_W"],
                                          emitted_W=image["emitted_W"]))
                    last = i
                amount,rate = _lag(source,rate,b-a,tau)
                if j>=0 and b<=gates[j][1]:
                    counts[j] = counts[j]+amount
                    if emit is not None and b==gates[j][1]:
                        row = _read(counts[j],detector,b-gates[j][0])
                        emit(j,dict(row))
                        counts[j] = {k:v for k,v in row.items() if k not in
                                     ("signal_e","variance_e2","collected_e")}

    def finish(pending=False):
        if pending:
            return dict(rate=np.asarray(rate).tolist(),trace=trace,
                        counts=[np.asarray(c).tolist() for c in counts])
        return dict(history=trace,final_rate_e_s=rate.tolist(),
                    exposures=counts if emit is not None else [_read(c,detector,b-a) for c,(a,b) in zip(counts,gates)])
    return add,finish


def _sample(row, detector, rng, count, bias_adu):
    """Sample a single exposure. Discard clipped observations, keep dark-subtracted signs."""
    signal = np.asarray(row["signal_e"])
    charge = rng.poisson(signal+row["dark_e_per_pixel"],size=(count,*signal.shape))
    gain = detector["gain_e_per_adu"]
    bits = detector["bit_depth"]
    if not 0<gain<np.inf or type(bits)!=int or not 1<=bits<=32 or not 0<=bias_adu<2**bits:
        raise ValueError("check ADC gain, bit depth and pedestal")
    codes = np.rint((charge+rng.normal(0,detector["read_noise_e"],charge.shape))/gain+bias_adu)
    clipped = ((charge>=detector["full_well_e"])|(codes<0)|(codes>=2**bits)).any(axis=(1,2))
    net = ((codes-bias_adu)*gain-row["dark_e_per_pixel"]).reshape(count,-1)
    total = net.sum(axis=1)
    xy = np.indices(signal.shape)[::-1].reshape(2,-1).T
    xy = (xy-(np.array(signal.shape[::-1])-1)/2)*detector["pixel_pitch_mm"]*1e-3
    valid = ~clipped & (total>0)
    return (net@xy)/np.where(valid,total,1)[:,None],valid,int(clipped.sum())


def _trials(cameras, specs, matrix, finite, *, count, seed, bias_adu):
    if type(count)!=int or count<=0 or type(seed)!=int or seed<0:
        raise ValueError("give a positive trial count and nonnegative seed")
    rng = np.random.default_rng(seed)
    results = []
    for j in range(len(cameras["reflected"]["exposures"])):
        pairs = [_sample(cameras[k]["exposures"][j],specs[k]["detector"],rng,count,bias_adu)
                 for k in ("reflected","transmitted")]
        y = np.hstack([p[0] for p in pairs])@matrix.T
        if finite:
            y = np.arctan(y)
        ok = pairs[0][1]&pairs[1][1]
        if j==0:
            reference,valid = y,ok
        use = valid&ok
        row = dict(usable=int(use.sum()),clipped=[p[2] for p in pairs],
                   nonpositive=[count-p[2]-int(p[1].sum()) for p in pairs])
        if use.any():
            row["quantiles_rad"] = np.quantile((y-reference)[use],[.025,.5,.975],axis=0).tolist()
        results.append(row)
    return results


def _digest(data):
    return hashlib.sha256(json.dumps(data,sort_keys=True,allow_nan=False).encode()).hexdigest()


def solve(*, case, reflected, transmitted, windows_s, calibration_rad_m,
          finite_axes=False, trials=None, budget=None, checkpoint=None, pixel_sink=None):
    if pixel_sink is not None and (budget is not None or trials is not None):
        raise ValueError("stream pixels in one run without random trials")
    if type(finite_axes)!=bool:
        raise ValueError("finite_axes must be boolean")
    saved = {}
    if budget is not None:
        key = _digest(["pixel1",case,reflected,transmitted,windows_s,calibration_rad_m,finite_axes,trials])
        if checkpoint is not None:
            saved = checkpoint["state"]
            if saved["job"]!=key or checkpoint["digest"]!=_digest(saved):
                raise ValueError("camera job or checkpoint changed")
    elif checkpoint is not None:
        raise ValueError("give a thermal iteration budget")
    if (case.get("spatial") or {}).get("cavity") is not None:
        raise ValueError("internal reflection is not a free port")
    matrix = np.asarray(calibration_rad_m,float)
    if matrix.shape!=(2,4) or not np.isfinite(matrix).all() or np.linalg.matrix_rank(matrix)<2:
        raise ValueError("give a rank two 2 by 4 centroid calibration")
    stop = 0.
    for a,b in windows_s:
        if not stop<=a<b<math.inf:
            raise ValueError("give disjoint ordered shutters")
        stop = b
    if not windows_s or stop>sum(s["dt_s"] for s in case["steps"]):
        raise ValueError("shutters must fit the thermal history")
    def writer(name):
        if pixel_sink is not None:
            return lambda j,row: pixel_sink(dict(arm=name,index=j,window_s=windows_s[j],pixels=row))

    arms = {k:_arm(v,windows_s,saved.get("arms",{}).get(k),writer(k)) for k,v in
            (("reflected",reflected),("transmitted",transmitted))}
    start = saved.get("time_s",0.)

    def accept(index,row,wave):
        nonlocal start
        for name,(add,_) in arms.items():
            add(start,row["time_s"],wave[name]["request"],wave["waves"]["impedance_ohm"],
                case["steps"][index].get("power_factor",1.))
        start = row["time_s"]

    if budget is None:
        data = hot_etalon._solve(**case,accepted=accept)
    else:
        data = hot_etalon.advance(case,budget=budget,checkpoint=saved.get("heat"),accepted=accept)
        if not data["complete"]:
            state = dict(job=key,time_s=start,heat=data.pop("checkpoint"),
                         arms={k:f(True) for k,(_,f) in arms.items()})
            return dict(thermal=data,complete=False,checkpoint=dict(state=state,digest=_digest(state)))
    cameras = {k:finish() for k,(_,finish) in arms.items()}
    drift = []
    reference = None
    for j,window in enumerate(windows_s):
        rows = [c["exposures"][j] for c in cameras.values()]
        result = dict(window_s=window,status="unavailable")
        if all(r["status"]=="ok" for r in rows):
            y = matrix@np.concatenate([r["centroid_m"] for r in rows])
            cov = sum(m@r["covariance_m2"]@m.T for m,r in zip(np.hsplit(matrix,2),rows))
            if finite_axes:
                scale = 1/(1+y*y)
                cov = scale[:,None]*cov*scale
                y = np.arctan(y)
            if j==0:
                reference = y,cov
            if reference is not None:
                result.update(status="ok",drift_rad=(y-reference[0]).tolist(),
                              covariance_rad2=(cov+reference[1] if j else 0*cov).tolist())
        drift.append(result)
    if trials is not None:
        samples = _trials(cameras,dict(reflected=reflected,transmitted=transmitted),
                          matrix,finite_axes,**trials)
        for row,sample in zip(drift,samples):
            row["trials"] = sample
    return dict(thermal=data,cameras=cameras,drift=drift,
                **({} if budget is None else dict(complete=True,checkpoint=None)),
                shared_reference_rad2=None if reference is None else reference[1].tolist())


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job",type=Path)
    parser.add_argument("--budget",type=int)
    parser.add_argument("--previous",type=Path)
    parser.add_argument("--pixels",type=Path)
    args = parser.parse_args()
    job = project.loads(args.job.read_text())
    if args.previous:
        old = project.loads(args.previous.read_text())
        if old["complete"]:
            parser.error("already complete")
        job["checkpoint"] = old["checkpoint"]
    if args.budget is not None:
        job["budget"] = args.budget
    if args.pixels:
        with args.pixels.open("x",encoding="utf8") as stream:
            result = solve(**job,pixel_sink=lambda row: print(json.dumps(row,allow_nan=False),file=stream))
    else:
        result = solve(**job)
    print(json.dumps(result,allow_nan=False))
