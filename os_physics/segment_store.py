"""Single-writer restart and exact replay of segmented solid histories."""
import argparse
import json
import math
from pathlib import Path
import sqlite3
from time import perf_counter

from . import project
from .frontier_store import _Clock, _digest, _dump, _open
from .study import read

_KEYS = {"partition_history": ("edits","history"), "follower_wear": ("batches","history"),
         "hot_etalon": ("steps", "steps"),
         "follower_stream": ("steps", "history"),
         "event_stream": ("segments", "steps"), "event_pulse": ("segments", "steps"), "solid_pulse": ("segments", "steps"), "follower_solid": ("steps", "history")}


def create(path, case, *, analysis, source, revision, schedule=None):
    """Archive an iterable of segments once. Pass a static case for external schedules."""
    if analysis not in _KEYS or not all(isinstance(v,str) and v.strip() for v in (source,revision)):
        raise ValueError("give supported analysis, source and revision")
    if analysis=="partition_history" and {"previous","restart"} & case.keys():
        raise ValueError("start from reference and fields")
    if analysis=="hot_etalon" and "restart" in case:
        raise ValueError("start hot_etalon with network.initial_K")
    name = _KEYS[analysis][0]
    base = dict(case)
    if schedule is None:
        schedule = base.pop(name)
    elif name in base:
        raise ValueError("specify the schedule only once")
    spec = dict(format="os-physics/segments-1",analysis=analysis,source=source,revision=revision,
                environment=project._environment(),base=base)
    with Path(path).open("xb"):
        pass
    with _open(path,True) as db, db:
        db.execute("BEGIN")
        db.execute("CREATE TABLE header(raw TEXT, digest TEXT)")
        db.execute("CREATE TABLE plan(i INTEGER PRIMARY KEY, raw TEXT, digest TEXT)")
        db.execute("CREATE TABLE results(i INTEGER PRIMARY KEY, raw TEXT, digest TEXT)")
        count = 0
        chain = _digest(_dump(spec))
        for item in schedule:
            if analysis=="follower_wear":
                if not isinstance(item,list) or not item:
                    raise ValueError("each wear batch needs a list of steps")
            elif not isinstance(item,dict):
                raise ValueError("each segment must be an object")
            raw = _dump(item)
            chain = _digest(chain+raw)
            db.execute("INSERT INTO plan VALUES(?,?,?)",(count,raw,chain))
            count += 1
        if not count:
            raise ValueError("empty schedule")
        raw = _dump(dict(**spec,count=count,plan_sha256=chain))
        db.execute("INSERT INTO header VALUES(?,?)",(raw,_digest(raw)))
    return count


def _header(db):
    raw,key = db.execute("SELECT raw,digest FROM header").fetchone()
    if _digest(raw)!=key:
        raise ValueError("case checksum mismatch")
    spec = json.loads(raw)
    if spec["format"]!="os-physics/segments-1":
        raise ValueError("unknown journal")
    return spec,key


def _saved(db,key,i):
    entry = db.execute("SELECT raw,digest FROM results WHERE i=?",(i,)).fetchone()
    if not entry or _digest(key+str(i)+entry[0])!=entry[1]:
        raise ValueError(f"absent or damaged result {i}")
    return json.loads(entry[0])


def sample(path,index,*,fields=()):
    """Read a verified individual segment, with zero-based local output indices."""
    if type(index) is not int or index<0:
        raise ValueError("use a nonnegative index")
    with _open(path) as db:
        spec,key = _header(db)
        row = _saved(db,key,index)
        if fields:
            row["result"] = {f:read(row["result"],f) for f in fields}
        return dict(index=index,analysis=spec["analysis"],revision=spec["revision"],
                    source=spec["source"],journal_sha256=key,**row)


def _summary(totals, fields, result, index, time_s):
    for field in fields:
        v = read(result,field)
        if type(v) not in (float,int) or not math.isfinite(v):
            raise ValueError(f"expected finite scalar at {field} in segment {index}")
        point = dict(value=v,index=index,time_s=time_s)
        row = totals.setdefault(field,dict(min=point,max=point,sum=0.))
        if v<row["min"]["value"]:
            row["min"] = point
        if v>row["max"]["value"]:
            row["max"] = point
        row["last"] = point
        row["sum"] += v
        if not math.isfinite(row["sum"]):
            raise ValueError(f"sum overflow at {field}")


def _plan(db, i, chain):
    item = db.execute("SELECT raw,digest FROM plan WHERE i=?",(i,)).fetchone()
    if not item or _digest(chain+item[0])!=item[1]:
        raise ValueError(f"damaged schedule at {i}")
    return item


def _boundary(db,key,n):
    if not n:
        return None,None
    row = _saved(db,key,n-1)
    return row["result"]["restart"],db.execute(
        "SELECT digest FROM results WHERE i=?",(n-1,)).fetchone()[0]


def _edit(case):
    from .partition_edit import _sequence
    state = case.pop("restart",None)
    if state:
        case.update(state)
    result = _sequence(**case)
    row = result["history"][0]
    # The readings belong to this edit. Lifetime numbers require the full stream.
    del result["lineage"]
    result["restart"] = dict(reference=row.get("retreat",case["edits"][0])["rebuilt"],fields=row["fields"],
                             previous=dict(time_s=row["time_s"],totals=row["totals"]))
    if "gauges" in row:
        result["restart"]["previous"]["gauges"] = row["gauges"]
    if "surfaces" in row:
        from .partition_surfaces import attach
        result["restart"]["reference"] = attach(result["restart"]["reference"],row["surfaces"])
    if "skin_history" in row:
        result["restart"]["previous"]["skin_history"] = row["skin_history"]
    return result


def _wear(case, continued):
    if continued:
        case.update(case.pop("restart"))
    result = project.run(case,"follower_wear")
    job = result["job"]
    result["history"][0]["time_s"] = job["restart"]["time_s"]
    result["restart"] = {k:job[k] for k in ("geometry","bodies","pairs","restart")}
    for key in ("directions","pending_m3"):
        result["restart"][key] = result[key]
    return result


def advance(path, *, revision, budget=None, time_budget_s=None, replay=False,
            checkpoint=None, fields=()):
    """Full verification by default. A trusted checkpoint checks only the boundary and new work."""
    start = perf_counter()
    clock = _Clock(time_budget_s)
    if budget is not None and (type(budget) is not int or budget<0):
        raise ValueError("use a nonnegative segment budget")
    if (not isinstance(fields,(list,tuple)) or any(not isinstance(f,str) or not f for f in fields)
            or len(fields)!=len(set(fields))):
        raise ValueError("give unique field paths")
    with _open(path,not replay) as db:
        spec,key = _header(db)
        if spec["revision"]!=revision or project._environment()!=spec["environment"]:
            raise ValueError("revision or runtime changed")
        name = spec["analysis"]
        sequence,history = _KEYS[name]
        total = spec.pop("count")
        expected = spec.pop("plan_sha256")
        chain = _digest(_dump(spec))
        done = db.execute("SELECT coalesce(max(i)+1,0) FROM results").fetchone()[0]
        stream = name in ("event_stream","follower_stream")
        if done<0 or (not stream and done>total):
            raise ValueError("unexpected extra results")
        cumulative = 0.
        totals = {}
        first,last = (0,done) if replay else (done,total)
        def position(index):
            if not stream or not index:
                return index,None
            prev = _saved(db,key,index-1)["result"]["command"]
            return prev["index"]+int(prev["cursor"] is None),prev["cursor"]

        if checkpoint is None:
            if (db.execute("SELECT count(*) FROM results").fetchone()[0]!=done or
                    db.execute("SELECT count(*) FROM plan").fetchone()[0]!=total):
                raise ValueError("incomplete schedule or results")
            command,cursor = position(first)
            verified = chain
            for i in range(total):
                _,verified = _plan(db,i,verified)
                if i<command:
                    chain = verified
            if verified!=expected:
                raise ValueError("incomplete schedule")
            for i in range(done):
                row = _saved(db,key,i)
                cumulative += row["solve_s"]
                if not replay:
                    _summary(totals,fields,row["result"],i,row["time_s"])
            restart,boundary = _boundary(db,key,first)
        else:
            raw = checkpoint["state"]
            if _digest(_dump(raw))!=checkpoint["sha256"]:
                raise ValueError("checkpoint checksum mismatch")
            state = json.loads(_dump(raw))
            first = state["next"]
            if (state["journal"]!=key or state["done"]!=done or state["replay"]!=replay
                    or not 0<=first<=(done if stream else last) or (not replay and first!=done)
                    or state["fields"]!=list(fields)):
                raise ValueError("stale or incompatible checkpoint")
            restart,boundary = _boundary(db,key,first)
            if boundary!=state["boundary"]:
                raise ValueError("changed checkpoint boundary")
            cumulative,chain,totals = state["solve_s"],state["chain"],state["summary"]
            command,cursor = position(first)
        advanced = 0
        while (first+advanced<done if replay else command<total):
            i = first+advanced
            if advanced==budget or clock.expired():
                break
            raw,next_chain = _plan(db,command,chain)
            if command+1==total and next_chain!=expected:
                raise ValueError("schedule checksum mismatch")
            case = dict(spec["base"], **{sequence:[json.loads(raw)]})
            if restart is not None:
                case.pop("initial",None)
                case["restart"] = restart
            tick = perf_counter()
            try:
                if name=="partition_history":
                    result = _edit(case)
                elif name=="follower_wear":
                    result = _wear(case,i>0)
                elif name=="hot_etalon":
                    state = case.pop("restart",None)
                    start_s = 0.
                    if state is not None:
                        start_s = state["time_s"]
                        case["network"] = dict(case["network"],initial_K=state["temperature_K"])
                    result = project.run(case,name)
                    step = result["steps"][0]
                    end = start_s+step["time_s"]
                    if not start_s<end<math.inf:
                        raise ValueError("check thermal step against accumulated time")
                    step.update(time_s=end,absorbed_J=result["absorbed_J"])
                    result["restart"] = dict(time_s=end,temperature_K=result["temperature_K"])
                elif name=="follower_stream":
                    from .follower_solid import _advance_piece
                    result,cursor = _advance_piece(**case,cursor=cursor)
                    result["command"] = dict(index=command,cursor=cursor)
                elif stream:
                    from .event_pulse import advance_piece
                    held = case.pop(sequence)[0]
                    piece,event,cursor,count = advance_piece(**case,command=held,cursor=cursor)
                    result = piece.pop("result")
                    result["command"] = dict(index=command,cursor=cursor,event=event,
                                             subdivisions=count,**piece)
                else:
                    result = project.run(case,name)
            except (ValueError,RuntimeError,TypeError,KeyError,ArithmeticError,IndexError) as exc:
                raise ValueError(f"{name} segment {i} pending: {exc}") from exc
            seconds = perf_counter()-tick
            restart = result["restart"]
            time_s = result[history][-1]["time_s"]
            _summary(totals,fields,result,i,time_s)
            if replay:
                if result != _saved(db,key,i)["result"]:
                    raise ValueError(f"replay differs at segment {i}")
            else:
                row = _dump(dict(result=result,solve_s=seconds,time_s=time_s))
                with db:
                    db.execute("INSERT INTO results VALUES(?,?,?)",(i,row,_digest(key+str(i)+row)))
                cumulative += seconds
            if cursor is None:
                chain = next_chain
                command += 1
            advanced += 1
        end = first+advanced
        committed = done if replay else end
        _,boundary = _boundary(db,key,end)
        state = dict(journal=key,done=committed,next=end,replay=replay,boundary=boundary,
                     chain=chain,solve_s=cumulative,fields=list(fields),summary=totals)
        size = (end if command==total else None) if stream else total
        return dict(total=size,commands=total,processed_commands=command,committed=committed,advanced=advanced,replay=replay,
                    complete=(end==done if replay else command==total),verified="full" if checkpoint is None else "local",
                    summary=totals,processed=end,checkpoint=dict(state=state,sha256=_digest(_dump(state))),
                    archived_solve_s=cumulative,elapsed_s=perf_counter()-start,
                    bytes=Path(path).stat().st_size,journal_sha256=key)


def _pulses(db,spec,key,start=0):
    count,last = db.execute("SELECT count(*),max(i) FROM results").fetchone()
    if count and last!=count-1:
        raise ValueError("missing pulse results")
    for i in range(start,count):
        result = _saved(db,key,i)["result"]
        if spec["analysis"]=="event_pulse":
            for piece in result["steps"][0]["pieces"]:
                yield i,piece["result"]
        else:
            yield i,result


def _projected_faces(faces, projection):
    """Restore post-restraint entry displacements and reference-area rigid fits."""
    import numpy as np
    from ._tag_pose import _Face
    updated = {}
    for name,face in faces.items():
        row,end = face["history"]
        d = np.asarray(row["displacement_m"])+np.asarray(projection)[face["nodes"]]
        fit = _Face(np.asarray(face["points_m"]),{():face["triangles"]},())
        rotation,translation,_,_ = fit.fit(d)
        entry = dict(row,displacement_m=d.tolist(),rotation=rotation.tolist(),
                     translation_m=translation.tolist())
        updated[name] = dict(face,history=[entry,end])
    return updated


def expose(path, detector, *, near, far, opaque=None, budget=None, checkpoint=None, trajectory=False, knot_sink=None):
    """Integrate asynchronous shutters from archived inertial faces, one segment at a time."""
    import numpy as np
    from . import ray_monitor

    started = perf_counter()
    calibration = dict(detector)
    if calibration.pop("kind","ray_monitor")!="ray_monitor" or not calibration.get("spot"):
        raise ValueError("give a ray_monitor spot")
    labels = dict(near=near,far=far)
    if opaque is not None:
        labels["opaque"] = opaque
    for name in ("near","far","opaque"):
        if calibration.pop(name,None) is not None:
            raise ValueError("use unbound detector inputs and named journal faces")
    windows = calibration.pop("exposures")
    if not windows or any(set(w)!={"near_s","far_s"} for w in windows):
        raise ValueError("give exposure pairs")
    bounds = np.asarray([[w["near_s"],w["far_s"]] for w in windows])
    if (bounds.shape!=(len(windows),2,2) or bounds.dtype.kind not in "iuf"
            or not np.isfinite(bounds).all() or np.any(bounds[:,:,0]>=bounds[:,:,1])):
        raise ValueError("give increasing finite start and end times")
    bounds = bounds.astype(float)
    settings = calibration.pop("criteria",None) or {}
    if set(settings)-{"limit_rad","target_rad"}:
        raise ValueError("only target_rad and limit_rad apply to integrated readings")
    totals = np.zeros((2,len(windows),2,6))
    compensation = np.zeros_like(totals)
    last = None
    traced = 0
    if trajectory and (budget is not None or checkpoint is not None):
        raise ValueError("request the pulse trajectory in one pass")
    if knot_sink is not None and trajectory!="bounds":
        raise ValueError("use bounds for streamed pulse knots")
    times,angles,jumps = [],[],[]
    previous = None
    with _open(path) as db:
        db.execute("BEGIN")
        spec,key = _header(db)
        base = spec["base"]
        if spec["analysis"] in ("event_stream","event_pulse"):
            base = base["model"]
        if not base.get("readout") or spec["analysis"] in ("follower_solid","follower_stream"):
            raise ValueError("use a tagged pulse with inertial observations")
        if budget is not None and (type(budget)!=int or budget<=0):
            raise ValueError("give a positive journal row budget")
        signature = _digest(key+json.dumps([detector,labels],sort_keys=True,allow_nan=False))
        start = 0
        if checkpoint is not None:
            state = checkpoint["state"]
            if (_digest(json.dumps(state,sort_keys=True,allow_nan=False))!=checkpoint["digest"]
                    or signature!=state["signature"]
                    or _boundary(db,key,state["start"])[1]!=state["boundary"]):
                raise ValueError("check exposure checkpoint and journal boundary")
            start,last,traced = state["start"],state["last"],state["traced"]
            totals[:] = state["totals"]
            compensation[:] = state["compensation"]
        end = start
        for i,result in _pulses(db,spec,key,start):
            if budget is not None and i>=start+budget:
                break
            end = i+1
            if result["invalid_since_s"] is not None:
                raise ValueError(f"invalid contact branch in segment {i}")
            faces = {k:result["inertial_observations"][label] for k,label in labels.items()}
            a,b = [r["time_s"] for r in faces["near"]["history"]]
            if (last is None and bounds.min()<a) or (last is not None and a!=last) or b<=a:
                raise ValueError("exposure before history or discontinuous clock")
            last = b
            starts = np.maximum(a,bounds[:,:,0])
            ends = np.minimum(b,bounds[:,:,1])
            in_span = trajectory and a<bounds.max() and b>bounds.min()
            if in_span or np.any(starts<ends):
                if np.any(result["steps"][0]["projection_m"]):
                    if trajectory!="bounds":
                        raise ValueError(f"displacement jump in segment {i}, refine or change the gate")
                    faces = _projected_faces(faces,result["steps"][0]["projection_m"])
                    if knot_sink is None:
                        jumps.append(a)
                physical,rigid = ray_monitor._trace_faces(**faces,criteria=settings,**calibration)
                traced += 1
                endpoints = {}
                for j,side in enumerate(("near","far")):
                    for mode,trace in enumerate((physical,rigid)):
                        def signal(row):
                            r = row[side]
                            return np.array([r["captured_W"],r["missed_W"],r["current_A"],
                                             *(r["current_A"]*np.asarray(r["uv_m"] or [0.,0.])),
                                             r.get("blocked_W",0.)])
                        left,right = map(signal,trace["samples"])
                        if trajectory and mode==0:
                            endpoints[side] = left,right
                        for w in np.flatnonzero(starts[:,j]<ends[:,j]):
                            lo,hi = starts[w,j],ends[w,j]
                            t = ((lo-a)+(hi-a))/(2*(b-a))
                            delta = (hi-lo)*((1-t)*left+t*right)
                            idx = mode,w,j
                            y = delta-compensation[idx]
                            updated = totals[idx]+y
                            compensation[idx] = (updated-totals[idx])-y
                            totals[idx] = updated
                if in_span:
                    for t in (max(a,bounds.min()),min(b,bounds.max())):
                        f = (t-a)/(b-a)
                        pair = [ray_monitor._gate(physical["reference"][side],np.array([0.,1.]),
                                                  (1-f)*left+f*right)
                                for side,(left,right) in endpoints.items()]
                        angle = None
                        if all(p["status"]=="hit" for p in pair):
                            diff = np.subtract(pair[1]["shift_m"],pair[0]["shift_m"])
                            angle = np.arctan2(diff,physical["baseline_m"]).tolist()
                        if knot_sink is not None:
                            if previous!=(t,angle) or (t==a and np.any(result["steps"][0]["projection_m"])):
                                known = previous is None or previous[0]==t or (
                                    previous[1] is not None and angle is not None)
                                knot_sink(float(t),angle,bool(known))
                                previous = t,angle
                        elif not times or t!=times[-1] or angle!=angles[-1] or (t==a and jumps and jumps[-1]==a):
                            times.append(float(t))
                            angles.append(angle)
            if last>=bounds.max():
                break
        if budget is not None and (last is None or last<bounds.max()):
            done = end==spec["count"]
            if spec["analysis"]=="event_stream" and end:
                cmd = _saved(db,key,end-1)["result"]["command"]
                done = cmd["index"]==spec["count"]-1 and cmd["cursor"] is None
            if done:
                raise ValueError("exposure beyond completed history")
            state = dict(signature=signature,start=end,boundary=_boundary(db,key,end)[1],
                         last=last,traced=traced,totals=totals.tolist(),
                         compensation=compensation.tolist())
            digest = _digest(json.dumps(state,sort_keys=True,allow_nan=False))
            return dict(checkpoint=dict(state=state,digest=digest),traced=traced)
    if last is None or last<bounds.max():
        raise ValueError("exposure beyond committed history")

    def reading(mode,w):
        pair = {side:ray_monitor._gate(physical["reference"][side],bounds[w,j],totals[mode,w,j])
                for j,side in enumerate(("near","far"))}
        ok = all(g["status"]=="hit" for g in pair.values())
        angle = None
        if ok:
            delta = np.array(pair["far"]["shift_m"])-pair["near"]["shift_m"]
            angle = np.arctan2(delta,physical["baseline_m"]).tolist()
        return dict(**pair,detected=ok,reading_rad=angle)

    rows = []
    for w in range(len(windows)):
        row,fit = reading(0,w),reading(1,w)
        difference = None
        if row["detected"] and fit["detected"]:
            difference = (np.array(row["reading_rad"])-fit["reading_rad"]).tolist()
        rows.append(dict(row,rigid_reading_rad=fit["reading_rad"],shape_contribution_rad=difference))
    extra = {}
    if trajectory and knot_sink is None:
        extra["trajectory"] = dict(times_s=times,reading_rad=angles,complete=None not in angles)
        if trajectory=="bounds":
            known = [bool(a==b or (p is not None and q is not None))
                     for a,b,p,q in zip(times,times[1:],angles,angles[1:])]
            extra["trajectory"].update(bounded=True,known=known,projection_s=jumps,
                                       missing_indices=[i for i,p in enumerate(angles) if p is None])
    return dict(journal_sha256=key,source=spec["source"],revision=spec["revision"],**extra,
                detector=detector,faces=labels,exposures=rows,traced=traced,
                exposure_summary=ray_monitor._gate_errors(rows,physical["summary"]),
                elapsed_s=perf_counter()-started)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action",required=True)
    gate = actions.add_parser("expose")
    gate.add_argument("path")
    gate.add_argument("detector",type=Path)
    gate.add_argument("--near",required=True)
    gate.add_argument("--far",required=True)
    gate.add_argument("--opaque")
    for name in ("start","resume","replay","sample"):
        cmd = actions.add_parser(name)
        cmd.add_argument("path")
        if name=="sample":
            cmd.add_argument("index",type=int)
            cmd.add_argument("--field",dest="fields",action="append",default=[])
            continue
        if name=="start":
            cmd.add_argument("input",type=Path)
            cmd.add_argument("--schedule",type=Path,help="one segment per JSON line")
            cmd.add_argument("--analysis",choices=_KEYS,required=True)
            cmd.add_argument("--source",required=True)
        if name!="start":
            cmd.add_argument("--from-report",type=Path)
        cmd.add_argument("--field",dest="fields",action="append",default=[])
        cmd.add_argument("--revision",required=True)
        cmd.add_argument("--budget",type=int)
        cmd.add_argument("--time-budget-s",type=float)
    args = vars(parser.parse_args())
    action = args.pop("action")
    try:
        report = args.pop("from_report",None)
        if report:
            args["checkpoint"] = project.loads(report.read_text(encoding="utf8"))["checkpoint"]
        if action=="start":
            case = project.loads(args.pop("input").read_text(encoding="utf8"))
            path = args.pop("schedule")
            options = dict(analysis=args.pop("analysis"),source=args.pop("source"),revision=args["revision"])
            if path:
                with path.open(encoding="utf8") as lines:
                    create(args["path"],case,schedule=map(project.loads,lines),**options)
            else:
                create(args["path"],case,**options)
        if action=="expose":
            args["detector"] = project.loads(args["detector"].read_text(encoding="utf8"))
            out = expose(**args)
        else:
            out = sample(**args) if action=="sample" else advance(**args,replay=action=="replay")
        print(json.dumps(out,allow_nan=False))
    except (OSError,sqlite3.Error,KeyError,TypeError,ValueError,IndexError,RuntimeError) as exc:
        parser.error(str(exc))


if __name__=="__main__":
    main()
