"""Compare registered probes and conservative amounts across independent journals."""
import argparse
from bisect import bisect_right
from hashlib import sha256
from itertools import combinations
from contextlib import ExitStack
import json
import math
from pathlib import Path
import sqlite3

import numpy as np

from . import field_store, project, segment_store
from .study import read


def _number(x):
    if type(x) not in (int, float) or not math.isfinite(x):
        raise ValueError("expected a finite number")
    return float(x)


def _vector(y):
    if not isinstance(y, list):
        y = [y]
    if not y:
        raise ValueError("empty probe")
    if None in y:
        return None
    return np.array([_number(x) for x in y])


def _fields(path, key, cursor, count):
    for i in range(cursor.get("index",0),count):
        step = path/f"step-{i:09d}"
        if not step.is_dir():
            raise ValueError("missing journal step")
        cursor["index"] = i+1
        yield field_store._read_step(step, key)


def _contact_rows(db,key,index,row,point):
    """Insert interior accepted points, keeping the last pre-edit limit exactly once."""
    steps = row.get("interval",{}).get("contact_steps",[])
    if not steps:
        yield row
        return
    site = row["lineage"][point]
    previous = segment_store._saved(db,key,index-1)["result"]["restart"]
    mesh = previous["reference"]
    start = previous["previous"]["time_s"]
    before = site["before"]
    if before:
        # Trace blocks follow first occurrence of each label in the cell list.
        target = site["body"],site["material"]
        labels = dict.fromkeys(zip(mesh["cell_bodies"],mesh["cell_regions"]))
        fields = previous["fields"]
        offset = 0
        for body,material in labels:
            ids = fields[body][material]["nodes"]
            if (body,material)==target:
                break
            offset += len(ids)
        nodes = mesh["tetrahedra"][before["cell"]]
        local = {node:offset+i for i,node in enumerate(ids)}
        trace = [local[i] for i in nodes]
        weights = np.array(before["shape"])
    for step in steps[:-1]:
        value = None
        if before:
            if [step["trace_nodes"][i] for i in trace]!=nodes:
                raise ValueError("inconsistent thermal trace")
            value = dict(temperature_K=float(weights @ np.array(step["temperature_K"])[trace]),
                         displacement_m=(weights @ np.array(
                             step["structure"]["displacement_m"])[nodes]).tolist())
        yield dict(time_s=start+step["elapsed_s"],contact_step=step,
                   lineage={point:dict(before=value,after=value)})
    yield dict(row,contact_step=steps[-1])


def _wear_rows(db,spec,key,index,result,body,point,field):
    """Sample both sides of each recession in undeformed material coordinates."""
    from . import gmsh
    old = spec["base"] if index==0 else segment_store._saved(
        db,key,index-1)["result"]["job"]
    new = result["job"]

    def probe(job,required):
        mesh = gmsh.read(**job["geometry"]["bodies"][body]["mesh"])
        try:
            return _probe(mesh,field,point,"nodes",{},None,None)
        except _Uncovered:
            if required:
                raise
            return None

    sample = probe(old,index==0)
    current = result["history"][0]
    steps = current["run"]["history"]
    for i,step in enumerate(steps):
        before = after = None
        if sample:
            before = after = {field:sample(step["bodies"][body]).tolist()}
            if i==len(steps)-1 and current["cuts"]:
                final = probe(new,False)
                after = None
                if final:
                    meshes = new["geometry"]["bodies"]
                    offset = sum(len(gmsh.read(**meshes[k]["mesh"])["nodes_m"])
                                 for k in meshes if k<body)
                    values = new["restart"][field][offset:]
                    after = {field:final({field:values}).tolist()}
        yield dict(step,lineage={body:dict(before=before,after=after)})


def _steps(db, spec, key, cursor, count, contact_point=None,wear=None):
    for i in range(cursor.get("index",0),count):
        result = segment_store._saved(db,key,i)["result"]
        results = (piece["result"] for piece in result["steps"][0]["pieces"]) if (
            spec["analysis"] == "event_pulse") else (result,)
        skip = cursor.get("skip",0)
        j = 0
        for item in results:
            rows = item.get("history", item.get("steps"))
            if wear is not None:
                rows = _wear_rows(db,spec,key,i,item,*wear)
            elif contact_point is not None:
                rows = _contact_rows(db,key,i,rows[0],contact_point)
            for row in rows:
                j += 1
                if j <= skip:
                    continue
                cursor["skip"] = j
                yield dict(row, invalid=item.get("invalid_since_s") is not None,
                           jump=any(any(v) for v in row.get("projection_m", [])))
        cursor.update(index=i+1, skip=0)


def _lines(stream, cursor):
    stream.seek(cursor.get("byte",stream.tell()))
    while line := stream.readline():
        cursor["byte"] = stream.tell()
        yield project.loads(line.decode("utf8"))


def _source(stack, path, cursor, through_index, contact_point=None,wear=None):
    restart = None
    path = Path(path)
    if path.is_dir():
        record = path/"case.json"
        spec = project.loads(record.read_text(encoding="utf8"))
        if spec["format"] not in ("os-physics/journal-1","os-physics/contact-stream-1"):
            raise ValueError("unknown field journal")
        key = field_store._digest(record)
        count = sum(1 for _ in path.glob("step-*"))
        rows = _fields(path, key, cursor, count)
        model = spec["case"]
        analysis = model.get("analysis", model.get("kind", "field"))
        if spec["format"] == "os-physics/contact-stream-1":
            start = model["thermal"]["times_s"][0]
            model = model["structure"]
            frame = model["frame"]
        else:
            frame = spec["frame"]
            start = None
    elif path.suffix == ".jsonl":
        stream = stack.enter_context(path.open("rb"))
        spec = project.loads(stream.readline().decode("utf8"))
        count = path.stat().st_size
        rows = _lines(stream,cursor)
        model = {}
        key, analysis, frame = None, "jsonl", spec["frame"]
        start = spec.get("start_s")
    else:
        db = stack.enter_context(segment_store._open(path))
        db.execute("BEGIN")
        spec, key = segment_store._header(db)
        count,last = db.execute("SELECT count(*),max(i) FROM results").fetchone()
        if count and last != count-1:
            raise ValueError("missing pulse results")
        if through_index is not None:
            if (type(through_index)!=int or not 0<=through_index<count
                    or spec["analysis"]!="follower_stream"):
                raise ValueError("select a committed follower_stream index")
            count = through_index+1
        rows = _steps(db, spec, key, cursor, count, contact_point, wear)
        base = spec["base"]
        model = base.get("model", base)
        model = model.get("structure", model.get("geometry"))
        if spec["analysis"] == "partition_history":
            model = base["reference"]
        if spec["analysis"] == "hot_etalon":
            model = (base.get("spatial") or {}).get("backing",{}).get("structure")
            if model is None:
                raise ValueError("hot_etalon comparison needs a registered backing frame")
        frame = model["frame"]
        analysis = spec["analysis"]
        restart = base.get("restart")
        state = restart or {}
        start = state.get("state", state).get("time_s", 0.)
        if analysis=="partition_history":
            start = None
    if through_index is not None and analysis!="follower_stream":
        raise ValueError("through_index needs a follower_stream journal")
    stamp = [str(path.resolve()),path.stat().st_mtime_ns,count,key]
    if cursor.setdefault("stamp",stamp) != stamp:
        raise ValueError("journal changed since checkpoint")
    info = dict(source=spec["source"], revision=spec["revision"], frame=frame,
                analysis=analysis, journal_sha256=key)
    return rows, model, start, info, spec.get("fields", {}), restart


def _lookup(row, path):
    try:
        return read(row, path)
    except ValueError:
        return None


class _Uncovered(ValueError):
    pass


def _probe(model, field, point_m, location, info, mids, edges):
    if (mids or edges) and location != "p2":
        raise ValueError("use p2 for midpoint data")
    if point_m is None:
        if location is not None:
            raise ValueError("spatial sampling needs point_m")
        return lambda row: _vector(_lookup(row, field))
    p = _vector(point_m)
    if p is None or p.shape != (3,) or location not in ("nodes", "cells", "p2"):
        raise ValueError("give xyz point_m and nodes, p2 or cells")
    x = np.asarray(model["nodes_m"], dtype=float)
    hits = []
    for i, cell in enumerate(model["tetrahedra"]):
        a, b, c, d = x[cell]
        weights = np.linalg.solve(np.array([b-a,c-a,d-a]).T, p-a)
        w = np.r_[1-weights.sum(), weights]
        if min(w) >= -1e-12:
            hits.append((i, cell, w))
    if not hits:
        raise _Uncovered("uncovered point or ambiguous cell trace")
    if location == "cells" and len(hits) != 1:
        raise ValueError("uncovered point or ambiguous cell trace")
    if len({frozenset(j for j,v in zip(c,w) if v>1e-12) for _,c,w in hits})>1:
        raise ValueError("ambiguous disconnected material traces")
    i, cell, w = hits[0]
    info.update(cell=i, nodes=cell, weights=w.tolist(), traces=len(hits))

    def sample(row):
        data = _lookup(row, field)
        if data is None:
            return None
        if location == "cells":
            return _vector(data[i])
        v = [_vector(data[j]) for j in cell]
        if any(y is None for y in v):
            return None
        if location != "p2":
            return w @ np.stack(v)
        prefix = field[:-len(field.split("/")[-1])]
        pairs = _lookup(row, edges or prefix+"mid_edges")
        values = _lookup(row, mids or prefix+"mid_"+field.split("/")[-1])
        if pairs is None or values is None or len(pairs)!=len(values):
            raise ValueError("missing quadratic edge data")
        lookup = {tuple(sorted(pair)):k for k,pair in enumerate(pairs)}
        if len(lookup)!=len(pairs):
            raise ValueError("duplicate quadratic edge")
        value = (w*(2*w-1)) @ np.stack(v)
        for a,b in combinations(range(4),2):
            k = lookup.get(tuple(sorted((cell[a],cell[b]))))
            if k is None:
                raise ValueError("missing quadratic edge")
            mid = _vector(values[k])
            if mid is None:
                return None
            value = _add(value,4*w[a]*w[b]*mid)
        return value
    return sample


def _gate(bounds):
    a,b = map(_number, bounds)
    if b <= a:
        raise ValueError("empty gate")
    return dict(start_s=a, end_s=b, covered_s=0., integral=None, cursor=a, gap=False)


def _value(row, t):
    a,b,u,v = row
    f = (t-a)/(b-a)
    return (1-f)*u+f*v


def _integral(row, lo, hi):
    return (_value(row, lo)*.5+_value(row, hi)*.5)*(hi-lo)


def _add(total, x):
    if total is None:
        return x
    if total.shape != x.shape:
        raise ValueError("different vector dimensions")
    return total+x


def _window(conditions, previous, current):
    """Intersect linear threshold crossings with the normalized interval."""
    lo,hi = 0.,1.
    for rule,a,b in zip(conditions,previous,current):
        if rule.get("hold")=="end":
            a = b
        if a is None or b is None:
            return None
        for key,sign in (("min",1),("max",-1)):
            if key not in rule:
                continue
            u,v = sign*(a-rule[key]),sign*(b-rule[key])
            if min(u,v)>=0:
                continue
            if max(u,v)<0:
                return ()
            fraction = _number(u/_number(u-v))
            if u<0:
                lo = max(lo,fraction)
            else:
                hi = min(hi,fraction)
    return (lo,hi) if hi>lo else ()


def _verified(rows, state, header):
    """Replay the exact decoded prefix before continuing with the same iterator."""
    digest = _hash(header)
    count = state.get("verified_rows",0)
    for _ in range(count):
        row = next(rows,None)
        if row is None:
            raise ValueError("short audited prefix")
        digest = _hash([digest,row])
    if digest != state.setdefault("prefix_digest",digest):
        raise ValueError("changed audited prefix")
    def remaining():
        nonlocal count,digest
        for row in rows:
            count += 1
            digest = _hash([digest,row])
            state.update(verified_rows=count,prefix_digest=digest)
            yield row
    return remaining()


def _schedules(controls):
    schedules = []
    for c in controls:
        if (set(c)-{"name","unit","source","offset_s","samples","hold","min","max"} or
                not all(isinstance(c.get(k),str) and c[k].strip() for k in ("name","source","unit"))
                or c.get("hold","linear") not in ("linear","start","end")
                or not {"min","max"}.intersection(c)
                or (_number(c["min"]) if "min" in c else -math.inf)>
                   (_number(c["max"]) if "max" in c else math.inf)):
            raise ValueError("give a named control, source, unit and ordered bounds")
        offset = _number(c.get("offset_s",0))
        times,values = [],[]
        for t,v in c["samples"]:
            times.append(_number(_number(t)+offset))
            values.append(None if v is None else _number(v))
        if len(times)<2 or any(a>=b for a,b in zip(times,times[1:])):
            raise ValueError("need increasing control times")
        schedules.append((c,times,values))
    return schedules


def _clip(piece,schedules,info):
    a,b = piece[:2]
    cuts = {a,b}
    for _,times,_ in schedules:
        cuts.update(times[bisect_right(times,a):bisect_right(times,b)])
    cuts = sorted(cuts)
    for lo,hi in zip(cuts,cuts[1:]):
        start,end = lo,hi
        for rule,times,values in schedules:
            i = bisect_right(times,lo)-1
            if i<0 or i+1==len(times):
                start = None
                break
            u,v = values[i:i+2]
            if rule.get("hold")=="start":
                v = u
            window = _window([rule],[u],[v])
            if window is None:
                start = None
                break
            if not window:
                end = lo
                continue
            t,z = times[i:i+2]
            f,h = window
            start = max(start,t+(z-t)*f)
            end = min(end,z if h==1 else t+(z-t)*h)
        if start is None:
            info["control_missing_s"] += hi-lo
        else:
            info["control_outside_s"] += (hi-lo)-max(0.,end-start)
            if end>start:
                yield start,end,_value(piece,start),_value(piece,end)


def _gated(stream,gates,schedules,info,state):
    def pending():
        queue = state["slices"]
        while queue:
            a,b,u,v = queue.pop()
            piece = a,b,np.asarray(u),np.asarray(v)
            for g in gates:
                lo,hi = max(a,g["start_s"]),min(b,g["end_s"])
                if hi>lo:
                    g["gap"] |= lo != g["cursor"]
                    g["cursor"] = hi
                    g["covered_s"] += hi-lo
                    g["integral"] = _add(g["integral"], _integral(piece, lo, hi))
            yield piece
    if state.get("slices"):
        yield from pending()
    for piece in stream:
        if piece is None:
            yield None
            continue
        state["slices"] = list(_clip(piece,schedules,info)) if schedules else [piece]
        if not state["slices"]:
            info["excluded"] += 1
            yield None
        else:
            state["slices"].reverse()
            yield from pending()


def _segments(rows, sample, info, start, kind, offset, masks, gap, reset, state, conditions,
              material_point=None, generation=None):
    last = state.get("last",None if start is None else _number(start)+offset)
    prev = _vector(state.get("prev"))
    for row in rows:
        piece = None
        t = _number(_number(row["time_s"])+offset)
        if last is not None and t <= last:
            raise ValueError("expected increasing clock")
        previous = state.get("conditions",[None]*len(conditions))
        values = [_lookup(row,r["path"]) for r in conditions]
        state["conditions"] = [None if y is None else _number(y) for y in values]
        flags = [_lookup(row,path) for path in masks]
        if any(type(flag) is not bool for flag in flags):
            raise ValueError("expected boolean mask")
        valid = all(flags) and not row.get("invalid")
        if material_point is None:
            y = following = sample(row) if valid else None
        else:
            record = row["lineage"][material_point]
            before,after = record["before"],record["after"]
            if "present" in state and state["present"] != (before is not None):
                raise ValueError("missing intervening material edit")
            count = info.setdefault("generations",int(before is not None))
            y = sample(before) if valid and before and generation in (None,count) else None
            count += int(before is None and after is not None)
            info["generations"] = count
            state["present"] = after is not None
            following = sample(after) if valid and after and generation in (None,count) else None
            if y is not None and following is not None:
                info["max_edit_jump"] = max(info.get("max_edit_jump",0.),
                                             float(np.linalg.norm(following-y)))
        info["samples"] += 1
        info["missing"] += int(y is None)
        info.setdefault("first_s", t if last is None else last)
        info["last_s"] = t
        if "through_index" in info:
            info["branch_value"] = None if y is None else y.tolist()
        if y is not None and info.setdefault("components",len(y)) != len(y):
            raise ValueError("variable probe dimension")
        if reset:
            marker = read(row,reset)
            if marker is not None:
                info["resets"] += 1
                prev = _vector(marker)
                if last is None or (prev is not None and y is not None and prev.shape != y.shape):
                    raise ValueError("check reset time and dimension")
        if last is not None:
            dt = t-last
            if (y is None or (kind != "interval" and prev is None)
                    or row.get("jump") or (gap is not None and dt > gap)):
                info["excluded"] += 1
            else:
                if kind == "point":
                    piece = last,t,prev,y
                else:
                    rate = (y if kind == "interval" else y-prev)/dt
                    piece = last,t,rate,rate
                if conditions:
                    limits = _window(conditions,previous,values)
                    if limits is None:
                        info["condition_missing_s"] += dt
                        piece = None
                    elif not limits:
                        info["outside_s"] += dt
                        piece = None
                    else:
                        f,h = limits
                        lo,hi = last+dt*f,t if h==1 else last+dt*h
                        info["outside_s"] += (lo-last)+(t-hi)
                        piece = (lo,hi,_value(piece,lo),_value(piece,hi)) if hi>lo else None
                if piece is None:
                    info["excluded"] += 1
        last,prev = t,following
        state.update(last=t,prev=following)
        yield piece


def _trace(stack, gates, state, *, path, field, unit, site, kind="point", point_m=None,
           location=None, offset_s=0., mask=None, max_gap_s=None, reset=None,
           body=None, mids=None, edges=None, through_index=None, from_restart=False,
           expected_journal=None, conditions=(), controls=(), audit=False, missing_reason=None,
           material_point=None, generation=None, audit_indices=None, contact_samples=False, wear_material=None):
    for r in conditions:
        if (not isinstance(r,dict) or set(r)-{"path","min","max","hold"} or
                not isinstance(r.get("path"),str) or not r["path"] or
                r.get("hold","linear") not in ("linear","end") or
                not {"min","max"}.intersection(r) or
                (_number(r["min"]) if "min" in r else -math.inf)>
                (_number(r["max"]) if "max" in r else math.inf)):
            raise ValueError("give a condition path and ordered finite bounds")
    masks = [] if mask is None else mask if isinstance(mask,list) else [mask]
    if any(not isinstance(k,str) or not k for k in masks):
        raise ValueError("give mask paths")
    if reset is not None and (kind!="cumulative" or not isinstance(reset,str) or not reset):
        raise ValueError("reset needs a cumulative meter and baseline path")
    if kind not in ("point", "interval", "cumulative") or not all(
            isinstance(s,str) and s.strip() for s in (field, unit, site)):
        raise ValueError("check kind, field, unit and site")
    if max_gap_s is not None and _number(max_gap_s) <= 0:
        raise ValueError("positive max_gap_s required")
    if type(audit) is not bool:
        raise ValueError("audit must be boolean")
    cursor = {} if audit else state
    if type(contact_samples)!=bool or (contact_samples and not material_point):
        raise ValueError("contact samples need a named material point")
    wear = None
    if wear_material is not None:
        if (not body or not wear_material or point_m is None or material_point is not None
                or location!="nodes" or kind!="point" or from_restart or generation is not None
                or field not in ("temperature_K","displacement_m")):
            raise ValueError("give wear body, material and nodal temperature or displacement point")
        wear = (body,point_m,field)
    rows, model, start, info, fields, restart = _source(
        stack,path,cursor,through_index,material_point if contact_samples else None,wear)
    if wear:
        if info["analysis"]!="follower_wear":
            raise ValueError("wear probes require a follower_wear journal")
        with segment_store._open(path) as db:
            if segment_store._header(db)[0]["base"]["materials"][body]!=wear_material:
                raise ValueError("wear material mismatch")
        start = None
        info.update(body=body,material=wear_material,material_point=body,generation=1)
    if contact_samples:
        info["contact_samples"] = True
    if audit:
        if state.setdefault("stamp",cursor["stamp"]) != cursor["stamp"]:
            raise ValueError("journal changed since checkpoint")
        rows = _verified(rows,state,[info,start,fields])
    if audit_indices is not None:
        if (not info["journal_sha256"] or Path(path).is_dir() or not audit_indices
                or not isinstance(audit_indices,list)
                or any(type(i)!=int or i<0 or i>=cursor["stamp"][2] for i in audit_indices)):
            raise ValueError("sample committed segment indices")
        checks = {str(i):_hash(segment_store.sample(path,i)) for i in audit_indices}
        if state.setdefault("spot",checks)!=checks:
            raise ValueError("changed sampled segment")
        info["audit_indices"] = audit_indices
    schedules = _schedules(controls)
    if schedules:
        info.update(controls=controls,control_missing_s=0.,control_outside_s=0.)
    if expected_journal is not None and info["journal_sha256"]!=expected_journal:
        raise ValueError("different branch journal")
    if through_index is not None:
        info["through_index"] = through_index
    if from_restart and (not restart or body is None or kind!="point" or mask is not None or
                         field not in ("temperature_K","displacement_m","current_m") or location!="nodes"):
        raise ValueError("restart needs an unmasked follower nodal point")
    units = dict(temperature_K="K", relative_m="m", inertial_m="m", stress_Pa="Pa",
                 total_stress_Pa="Pa", velocity_m_s="m/s", support_N="N")
    units.update(displacement_m="m",current_m="m")
    expected = units.get(field.removeprefix("backing/").removeprefix("structure/").split("/")[0])
    if expected and unit != expected:
        raise ValueError("field unit mismatch")
    for name, spec in fields.items():
        prefix = spec.get("path", name)
        if (field == prefix or field.startswith(prefix+"/")) and spec.get("unit") != unit:
            raise ValueError("field unit mismatch")
    if info["analysis"] == "jsonl" and (field not in fields or fields[field]["site"] != site
                                           or fields[field]["unit"] != unit
                                           or fields[field].get("kind","point") != kind):
        raise ValueError("unknown measurement site or field")
    info.update(field=field, unit=unit, site=site, kind=kind, point_m=point_m,
                location=location, offset_s=offset_s, mask=mask, max_gap_s=max_gap_s)
    if missing_reason is not None:
        if not from_restart or info["analysis"]!="follower_stream":
            raise ValueError("missing material needs a follower restart")
        info.update(missing_reason=missing_reason,body=body)
    elif body is not None and not wear:
        from . import gmsh
        if info["analysis"] not in ("follower_stream","follower_solid") or point_m is None:
            raise ValueError("use body for follower material probes")
        meshes = model["bodies"]
        model = gmsh.read(**meshes[body]["mesh"])
        if from_restart and "info" not in state:
            offset = sum(len(gmsh.read(**meshes[k]["mesh"])["nodes_m"]) for k in meshes if k<body)
            ids = slice(offset,offset+len(model["nodes_m"]))
            if field=="current_m":
                pose = restart["poses"][body]
                u = np.asarray(restart["displacement_m"][ids])
                values = ((model["nodes_m"]+u) @ np.asarray(pose["rotation"]).T
                          + pose["translation_m"]).tolist()
            else:
                values = restart[field][ids]
            initial_row = dict(bodies={body:{field:values}})
        info["body"] = body
        field = "bodies/"+body+"/"+field
    if info["analysis"] == "hot_etalon" and point_m is not None:
        if field=="backing/displacement_m":
            if location != ("p2" if model.get("order",1)==2 else "nodes"):
                raise ValueError("use the backing displacement order")
        elif field != "backing/stress_Pa" or location != "cells" or unit != "Pa":
            raise ValueError("sample backing displacement or cell stress")
    if info["analysis"]=="surface_contact" and point_m is not None:
        if field in ("temperature_K","structure/displacement_m"):
            if location != ("p2" if model.get("order",1)==2 else "nodes"):
                raise ValueError("use the contact mesh order")
            if location=="p2" and edges is None:
                edges = "structure/mid_edges"
    sample = (lambda row: None) if missing_reason else _probe(
        model, field, None if wear else point_m, None if wear else location, info, mids, edges)
    if generation is not None and (not material_point or type(generation)!=int or generation<1):
        raise ValueError("give a positive material point generation")
    if material_point is not None:
        if (info["analysis"]!="partition_history" or kind!="point" or point_m is not None
                or field not in ("temperature_K","displacement_m") or body is not None):
            raise ValueError("use a named partition temperature or displacement probe")
        with segment_store._open(path) as db:
            probe = segment_store._header(db)[0]["base"]["points"][material_point]
        info.update(material_point=material_point,generation=generation,**probe)
    if wear:
        material_point,generation = body,1
    if from_restart and "info" not in state:
        initial = None if missing_reason else sample(initial_row).tolist()
        state["prev"] = initial
        info.update(restart_value=initial,restart_s=start+offset_s)
    if conditions:
        info.update(conditions=list(conditions),outside_s=0.,condition_missing_s=0.)
    info.update(samples=0,missing=0,excluded=0,resets=0,reset=reset)
    info = state.setdefault("info",info)

    stream = _segments(rows,sample,info,start,kind,_number(offset_s),masks,max_gap_s,
                       reset,state,conditions,material_point,generation)
    return _gated(stream,gates,schedules,info,state),info


def _chain(stack,gates,state,side):
    parts = side.get("parts")
    if parts is None:
        return _trace(stack,gates,state,**side)
    if not parts or "path" in side:
        raise ValueError("give nonempty parts instead of path")
    base = {k:v for k,v in side.items() if k!="parts"}
    sources = []
    for i,part in enumerate(parts):
        if set(part)-{"path","body","offset_s","field","location","mids","edges","through_index",
                      "from_restart","expected_journal","missing_reason"}:
            raise ValueError("keep probe identity across edits")
        sources.append(_trace(stack,gates,state.setdefault(str(i),{}),**dict(base,**part)))
    frame = sources[0][1]["frame"]
    if any(info["frame"]!=frame for _,info in sources):
        raise ValueError("different frames across edits")
    summary = state.setdefault("summary",{})
    summary.update(frame=frame,kind=base.get("kind","point"),site=base["site"],
                   unit=base["unit"],point_m=base.get("point_m"),parts=[v for _,v in sources])

    def sequence():
        for i,(stream,info) in enumerate(sources):
            if i>=state.get("part",0):
                for piece in stream:
                    if "end" in state and info["first_s"]<state["end"]:
                        raise ValueError("overlapping history parts")
                    yield piece
                if "last_s" in info:
                    state["end"] = info["last_s"]
                state["part"] = i+1
            if "components" in info and summary.setdefault("components",info["components"])!=info["components"]:
                raise ValueError("variable probe dimension across edits")
        for key in ("samples","missing","excluded","resets"):
            summary[key] = sum(info[key] for _,info in sources)
        summary["jumps"] = []
        for (_,a),(_,b) in zip(sources,sources[1:]):
            if "restart_s" in b and "branch_value" in a and a["last_s"]==b["restart_s"]:
                u,v = a["branch_value"],b["restart_value"]
                summary["jumps"].append(dict(time_s=b["restart_s"],before=u,after=v,
                    difference=None if u is None or v is None else (np.asarray(v)-u).tolist()))
    return sequence(),summary


def _common(l,r,state,budget):
    duration = state.get("duration",0.)
    norm = state.get("norm",0.)
    left,right = (_vector(state.get(k)) for k in ("left","right"))
    peak = state.get("peak")
    pending = state.setdefault("pending",[None,None])
    done = state.setdefault("done",[False,False])
    consumed = 0
    while not all(done):
        for i,stream in enumerate((l,r)):
            while pending[i] is None and not done[i]:
                if budget is not None and consumed>=budget:
                    state.update(duration=duration,norm=norm,left=left,right=right,peak=peak)
                    return None
                try:
                    pending[i] = next(stream)
                    consumed += 1
                except StopIteration:
                    done[i] = True
        if any(done):
            pending[:] = [None,None]
            continue
        x,y = ((a,b,np.asarray(u),np.asarray(v)) for a,b,u,v in pending)
        lo,hi = max(x[0],y[0]),min(x[1],y[1])
        if hi > lo:
            left = _add(left, _integral(x,lo,hi))
            right = _add(right, _integral(y,lo,hi))
            if left.shape != right.shape:
                raise ValueError("different vector dimensions")
            a,b = (_value(y,t)-_value(x,t) for t in (lo,hi))
            duration += hi-lo
            norm = math.hypot(norm, math.sqrt((hi-lo)/6)*math.hypot(*a,*b,*(a+b)))
            for t,d in ((lo,a),(hi,b)):
                size = math.hypot(*d)
                if peak is None or size > peak["norm"]:
                    peak = dict(time_s=t, norm=size, difference=d.tolist())
        tx,ty = x[1],y[1]
        if tx <= ty:
            pending[0] = None
        if ty <= tx:
            pending[1] = None
    return dict(compared_s=duration, rms=norm/math.sqrt(duration) if duration else None,
                peak=peak, left_integral=None if left is None else left.tolist(),
                right_integral=None if right is None else right.tolist())


def _finish(g, point):
    complete = g.pop("cursor") == g["end_s"]
    complete &= not g.pop("gap")
    total = g["integral"]
    g["integral"] = None if total is None else total.tolist()
    value = total/(g["end_s"]-g["start_s"]) if point and complete else total
    g["value"] = value.tolist() if complete else None
    return value if complete else None


def _hash(obj):
    return sha256(json.dumps(obj,sort_keys=True,allow_nan=False,default=str).encode()).hexdigest()


def compare(left, right, *, gates=(), budget=None, checkpoint=None):
    """Pair independent gates. Point readings compare means, amounts compare totals."""
    if budget is not None and (type(budget)!=int or budget<1):
        raise ValueError("positive row budget required")
    key = _hash(["comparison-1",left,right,gates])
    if checkpoint is None:
        state = dict(key=key,a={},b={},merge={},pairs=[dict(left=_gate(a),right=_gate(b)) for a,b in gates])
    else:
        state = json.loads(json.dumps(checkpoint["state"]))
        if key!=state["key"] or _hash(state)!=checkpoint["digest"]:
            raise ValueError("different comparison or damaged checkpoint")
    pairs = state["pairs"]
    for pair in pairs:
        for gate in pair.values():
            gate["integral"] = _vector(gate["integral"])
    with ExitStack() as stack, np.errstate(over="raise", invalid="raise", divide="raise"):
        l,a = _chain(stack,[p["left"] for p in pairs],state["a"],left)
        r,b = _chain(stack,[p["right"] for p in pairs],state["b"],right)
        point = a["kind"] == "point"
        if (point != (b["kind"] == "point") or any(a[k] != b[k] for k in ("frame","unit","site"))
                or (a["point_m"] is not None and b["point_m"] is not None and
                    not np.array_equal(a["point_m"], b["point_m"]))):
            raise ValueError("check probe identity, unit, frame and amount semantics")
        if "material_point" in a and "material_point" in b and any(
                a[k]!=b[k] for k in ("body","material","generation")):
            raise ValueError("different material probes")
        result = _common(l,r,state["merge"],budget)
        if result is None:
            state = json.loads(json.dumps(state,allow_nan=False,default=lambda v:v.tolist()))
            return dict(complete=False,checkpoint=dict(state=state,digest=_hash(state)))
        if "components" in a and "components" in b and a["components"] != b["components"]:
            raise ValueError("different vector dimensions")
        for pair in pairs:
            x,y = (_finish(g,point) for g in (pair["left"],pair["right"]))
            pair["difference"] = None if x is None or y is None else (y-x).tolist()
        report = dict(complete=True,left=a,right=b,gates=pairs,signal="point" if point else "rate",**result)
        json.dumps(report,allow_nan=False)
        return report


def branch_probe(before, after, index, *, body, point_m, field, site, edit=None):
    """Recompute a tracked transfer and bind both sides of a surviving material probe."""
    from . import follower_remesh
    if field not in ("temperature_K","displacement_m","current_m"):
        raise ValueError("choose a nodal temperature, displacement or placed coordinate")
    with segment_store._open(after) as db:
        spec,key = segment_store._header(db)
    base = spec["base"]
    if spec["analysis"]!="follower_stream" or not base.get("restart"):
        raise ValueError("expected a restarted follower_stream")
    if edit is not None and (body not in edit["old_material"] or
                             edit["old_material"][body]!=edit["new_material"].get(body)):
        raise ValueError("material was removed or replaced")
    result = follower_remesh.from_archive(before,index,rebuilt=base["geometry"],edit=edit)
    if _hash(result["job"])!=_hash(base):
        raise ValueError("restart differs from the reconstructed branch")
    return dict(parts=[dict(path=str(before),through_index=index,
                            expected_journal=result["archive"]["journal_sha256"]),
                       dict(path=str(after),from_restart=True,expected_journal=key)],
                body=body,point_m=point_m,field=field,site=site,location="nodes",
                unit="K" if field=="temperature_K" else "m")


def material_history(events, *, point):
    """Group one-sided partition_edit readings by uninterrupted material lifetime."""
    observations = []
    identity = None
    frame = None
    generation = 0
    active = None
    for event in events:
        t = _number(event["time_s"])
        if observations and t<=observations[-1]["time_s"]:
            raise ValueError("need ordered edit times")
        if frame is not None and event["frame"]!=frame:
            raise ValueError("changed material frame")
        frame = event["frame"]
        record = event["lineage"][point]
        label = {k:record[k] for k in ("body","material","point_m")}
        if identity is not None and label!=identity:
            raise ValueError("changed material probe")
        identity = label
        before,after = record["before"],record["after"]
        present = before is not None
        if active is not None and active!=present:
            raise ValueError("missing intervening material edit")
        active = after is not None
        status = (("missing","added"),("removed","retained"))[present][active]
        if status=="retained" and record["status"]=="replaced":
            status = "replaced"
        if status!=record["status"]:
            raise ValueError("inconsistent lineage")
        if (not observations and present) or status=="added":
            generation += 1
        before_id = generation if present else None
        if status=="replaced":
            generation += 1
        jump = None
        if status=="retained":
            jump = {k:(np.asarray(after[k])-before[k]).tolist() for k in
                    ("temperature_K","displacement_m")}
        observations.append(dict(time_s=t,status=status,before=before,after=after,
                                 before_id=before_id,
                                 after_id=generation if active else None,jump=jump))
    if not observations:
        raise ValueError("need material edits")
    return dict(point=point,frame=frame,**identity,generations=generation,events=observations)


def lineage_probe(path, branches, *, body, point_m, field, site, material):
    """Verify successive follower branches. Never bridge a cut by reacquiring fill."""
    from . import follower_remesh, gmsh
    if field not in ("temperature_K","displacement_m","current_m"):
        raise ValueError("choose a nodal follower field")
    parts = []
    lost = False
    expected = None
    for branch in [*branches,None]:
        with segment_store._open(path) as db:
            spec,key = segment_store._header(db)
        base = spec["base"]
        if spec["analysis"]!="follower_stream" or (expected is not None and
                _hash(expected)!=_hash(base)):
            raise ValueError("restart differs from the reconstructed branch")
        reason = None
        if body not in base["geometry"]["bodies"]:
            reason = "body absent"
        elif lost:
            reason = "original material lost"
        else:
            mesh = gmsh.read(**base["geometry"]["bodies"][body]["mesh"])
            try:
                _probe(mesh,field,point_m,"nodes",{},None,None)
            except ValueError as error:
                if "uncovered" not in str(error):
                    raise
                reason = "point outside"
        if not parts and reason:
            raise ValueError("initial material point missing")
        lost |= bool(reason)
        part = dict(path=str(path),expected_journal=key,from_restart=bool(parts),
                    missing_reason=reason)
        parts.append(part)
        if branch is None:
            break
        edit = branch.get("edit")
        if edit is not None:
            if edit["old_material"].get(body)!=material:
                raise ValueError("different material at edit")
            material = edit["new_material"].get(body)
            lost |= material!=edit["old_material"].get(body)
        index = part["through_index"] = branch["index"]
        with segment_store._open(branch["path"]) as db:
            target,_ = segment_store._header(db)
        result = follower_remesh.from_archive(path,index,rebuilt=target["base"]["geometry"],edit=edit)
        expected = result["job"]
        path = branch["path"]
    return dict(parts=parts,body=body,point_m=point_m,field=field,site=site,
                location="nodes",unit="K" if field=="temperature_K" else "m")


def batch(jobs, *, budget, checkpoint=None):
    """Spend a shared row budget in round robin order on named comparisons."""
    if type(budget)!=int or budget<1 or not jobs or any(
            not isinstance(k,str) or not k or set(v)-{"left","right","gates"} for k,v in jobs.items()):
        raise ValueError("give named comparison jobs and a positive budget")
    key = _hash(["batch-1",list(jobs.items())])
    state = dict(key=key,queue=list(jobs),reports={})
    if checkpoint is not None:
        state = json.loads(json.dumps(checkpoint["state"]))
        if state["key"]!=key or _hash(state)!=checkpoint["digest"]:
            raise ValueError("changed batch or damaged checkpoint")
    queue,reports = state["queue"],state["reports"]
    while budget and queue:
        n = len(queue)
        chunk = max(1,budget//n)
        name = queue.pop(0)
        reports[name] = compare(**jobs[name],budget=chunk,
                                checkpoint=reports.get(name,{}).get("checkpoint"))
        if not reports[name]["complete"]:
            queue.append(name)
        budget -= chunk
    if queue:
        return dict(complete=False,checkpoint=dict(state=state,digest=_hash(state)))
    return dict(complete=True,reports=reports)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job",type=Path)
    try:
        job = project.loads(parser.parse_args().job.read_text(encoding="utf8"))
        print(json.dumps((batch if "jobs" in job else compare)(**job)))
    except (ValueError,KeyError,TypeError,IndexError,ArithmeticError,sqlite3.Error,OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
