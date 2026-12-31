"""Time-weighted scalar differences between pulse journals on separate clocks."""
import argparse
import json
import math
import sqlite3
from .segment_store import _open, _header, _pulses
from .study import read


def _intervals(samples, stats, gap):
    previous = None
    for t,y,jump,changed in samples:
        if not math.isfinite(t) or (previous and t<=previous[0]):
            raise ValueError("expected strictly increasing finite sample clocks")
        if y is not None and (type(y) not in (int,float) or not math.isfinite(y)):
            raise ValueError("expected finite scalar or missing sample")
        if previous is None:
            stats["first_s"] = t
        stats["last_s"] = t
        for name,flag in (("missing",y is None),("projection",jump),("change",changed)):
            if flag:
                stats[name] = stats.get(name,0)+1
                stats.setdefault("first_"+name+"_s",t)
        if previous:
            a,v = previous
            long = gap is not None and t-a>gap
            if long:
                stats["gaps"] = stats.get("gaps",0)+1
                stats.setdefault("first_gap_s",a)
            if not long and not jump and v is not None and y is not None:
                yield a,t,v,y
        previous = t,y


def integrate(left,right,*,limit,max_gap_s=None,max_windows=100):
    """Each sample is (time_s, value or None, jump since last, branch changed)."""
    if (type(limit) not in (float,int) or not 0<=limit<math.inf or
            type(max_windows) is not int or max_windows<0 or
            (max_gap_s is not None and
             (type(max_gap_s) not in (float,int) or not 0<max_gap_s<math.inf))):
        raise ValueError("check limit, max_gap_s and max_windows")
    diagnostics = [{},{}]
    l,r = (_intervals(samples,stats,max_gap_s)
           for samples,stats in zip((left,right),diagnostics))
    x,y = next(l,None),next(r,None)
    duration = norm = excess = 0.
    peak = previous = None
    windows = []
    count = 0

    def value(row,t):
        a,b,u,v = row
        f = (t-a)/(b-a)
        return (1-f)*u+f*v

    while x and y:
        lo,hi = max(x[0],y[0]),min(x[1],y[1])
        if hi>lo:
            a,b = (value(y,t)-value(x,t) for t in (lo,hi))
            dt = hi-lo
            duration += dt
            # Simpson quadrature is exact for a squared affine difference.
            norm = math.hypot(norm,math.sqrt(dt/6)*math.hypot(a,b,a+b))
            if not math.isfinite(norm):
                raise ValueError("difference integral overflow")
            for t,d in ((lo,a),(hi,b)):
                if peak is None or abs(d)>abs(peak["difference"]):
                    peak = dict(time_s=t,difference=d)
            cuts = [lo,hi]
            for level in (-limit,limit):
                if min(a,b)<level<max(a,b):
                    cuts.append(lo+dt*((level-a)/(b-a)))
            cuts.sort()
            for start,end in zip(cuts,cuts[1:]):
                if end<=start:
                    continue
                d = a+(b-a)*(((start-lo)+(end-lo))/(2*dt))
                if abs(d)<=limit:
                    continue
                sign = 1 if d>0 else -1
                if previous is not None and previous["end_s"]==start and previous["sign"]==sign:
                    previous["end_s"] = end
                else:
                    count += 1
                    previous = dict(start_s=start,end_s=end,sign=sign)
                    if count<=max_windows:
                        windows.append(previous)
                excess += end-start
        tx,ty = x[1],y[1]
        if tx<=ty:
            x = next(l,None)
        if ty<=tx:
            y = next(r,None)
    for stream in (l,r):
        for _ in stream:
            pass
    overlap = 0.
    if all(diagnostics):
        overlap = max(0.,min(s["last_s"] for s in diagnostics)-max(s["first_s"] for s in diagnostics))
    return dict(left=diagnostics[0],right=diagnostics[1],overlap_s=overlap,
                compared_s=duration,excluded_s=max(0.,overlap-duration),
                rms=norm/math.sqrt(duration) if duration else None,peak=peak,
                limit=limit,above_s=excess,window_count=count,windows=windows)


def _samples(db,spec,key,field):
    for _,result in _pulses(db,spec,key):
        row = result["steps"][0]
        try:
            y = read(row,field)
        except ValueError:
            y = None
        if result.get("invalid_since_s") is not None:
            y = None
        yield (row["time_s"],y,any(any(v) for v in row["projection_m"]),
               bool(row.get("stops",{}).get("changed")))


def compare(left,right,*,field,unit,right_field=None,**options):
    """Use paths relative to a single accepted step. Caller establishes units and site identity."""
    if not field or not unit.strip():
        raise ValueError("give field and unit")
    with _open(left) as a,_open(right) as b:
        traces,metadata = [],[]
        for db,path in ((a,field),(b,right_field or field)):
            db.execute("BEGIN")
            spec,key = _header(db)
            if spec["analysis"] not in ("solid_pulse","event_stream","event_pulse"):
                raise ValueError("expected solid or event pulse")
            base = spec["base"] if spec["analysis"]=="solid_pulse" else spec["base"]["model"]
            traces.append(_samples(db,spec,key,path))
            metadata.append(dict(journal_sha256=key,source=spec["source"],field=path,
                                 frame=base["structure"]["frame"],revision=spec["revision"]))
        if metadata[0]["frame"]!=metadata[1]["frame"]:
            raise ValueError("different reference frames")
        report = integrate(*traces,**options)
        for name,info in zip(("left","right"),metadata):
            report[name].update(info)
        return dict(unit=unit,**report)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("left")
    p.add_argument("right")
    p.add_argument("--field",required=True)
    p.add_argument("--right-field")
    p.add_argument("--unit",required=True)
    p.add_argument("--limit",required=True,type=float)
    p.add_argument("--max-gap-s",type=float)
    p.add_argument("--max-windows",type=int,default=100)
    try:
        print(json.dumps(compare(**vars(p.parse_args())),allow_nan=False))
    except (ValueError,KeyError,TypeError,IndexError,ArithmeticError,sqlite3.Error) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
