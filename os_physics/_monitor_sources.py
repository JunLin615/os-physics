"""Dynamic sources for fixed-beam exposure comparisons."""
import json
import numpy as np

from . import history_compare as hc, segment_store, partition_edit


def stage_clock(case, name, frame, offset_s=0., max_gap_s=None):
    from . import solve
    result = solve(case)
    if result["frame"] != frame:
        raise ValueError("register stage and mount in one frame")
    i = result["order"].index(name)
    stages = case["stages"][:i+1]
    pivot = np.array(stages[-1]["centre_m"])
    axes = np.array([s.get("axis",[0.]*3) for s in stages])
    offset = hc._number(offset_s)
    if max_gap_s is not None and hc._number(max_gap_s)<=0:
        raise ValueError("use positive stage clock gap")

    def pieces(rotation):
        prior = None
        for row in result["motion"]["samples"]:
            t = row["time_s"]+offset
            q = np.asarray(row["pose_m_rad"][i])
            value = q[3:] if rotation else q[:3]+row["travel_m"][:i+1]@axes
            if prior is not None and (max_gap_s is None or t-last<=max_gap_s):
                yield last,t,prior,value
            last,prior = t,value
    meta = dict(stage=name,frame=frame,offset_s=offset,pivot_m=pivot.tolist())
    return pieces(False),pieces(True),pivot,meta


def partition(path, frame, offset, gap, *, index, faces, observations, include_initial=False):
    """Bind a single pre-edit contact interval to material-specific surface traces."""
    if type(index)!=int or index<1:
        raise ValueError("select an advance after an initial edit")
    with segment_store._open(path) as db:
        db.execute("BEGIN")
        spec,key = segment_store._header(db)
        if spec["analysis"]!="partition_history":
            raise ValueError("select a partition journal")
        prev = segment_store._saved(db,key,index-1)["result"]["restart"]
        row = segment_store._saved(db,key,index)["result"]["history"][0]
    mesh = prev["reference"]
    steps = row.get("interval",{}).get("contact_steps",[])
    if mesh["frame"]!=frame or len(steps)<(1 if include_initial else 2):
        raise ValueError("need two registered contact samples")
    groups = partition_edit._split(mesh,spec["base"]["capacity_J_m3K"])
    traces = {}
    nodes = []
    for pair,group in groups.items():
        traces[pair] = {n:len(nodes)+j for j,n in enumerate(group["nodes"])}
        nodes.extend(group["nodes"])
    xyz = np.array(mesh["nodes_m"])[nodes]
    surfaces = {}
    for body,material,label in faces:
        part = body,material
        triangles = mesh["faces"][label]
        cells = [set(mesh["tetrahedra"][j]) for j in groups[part]["cells"]]
        if ((body,label) in surfaces or not triangles
                or any(sum(set(tri)<=c for c in cells)!=1 for tri in triangles)):
            raise ValueError("select distinct faces on the named material boundary")
        surfaces[body,label] = [[traces[part][n] for n in tri] for tri in triangles]

    def intervals():
        previous = None
        if include_initial:
            if "initial" not in steps[0]:
                raise ValueError("rebuild the journal with initial contact positions")
            first = steps[0]["initial"]
            last = prev["previous"]["time_s"]+offset
            previous = dict(u=np.asarray(first["current_m"])[nodes]-xyz,
                            base=np.asarray(first["base_displacement_m"])[nodes],
                            temperature_K=np.asarray(first["temperature_K"]))
        for s in steps:
            if s["trace_nodes"]!=nodes:
                raise ValueError("thermal trace mismatch")
            t = prev["previous"]["time_s"]+s["elapsed_s"]+offset
            if include_initial and s is steps[-1]:
                t = row["time_s"]+offset
            u = np.asarray(s["structure"]["current_m"])[nodes]-xyz
            if "base_displacement_m" in s["structure"]:
                base = np.asarray(s["structure"]["base_displacement_m"])[nodes]
            else:
                base = u-np.asarray(s["structure"]["displacement_m"])[nodes]
            fields = dict(u=u,base=base,temperature_K=np.asarray(s["temperature_K"]))
            if previous is not None and (gap is None or t-last<=gap):
                yield last,t,previous,fields,s["contact"]["slip_work_J"]
            previous,last = fields,t
    info = dict(journal_sha256=key,index=index,source=spec["source"],revision=spec["revision"])
    return intervals(),info,xyz,surfaces,observations


def rebind(path,frame,offset,gap,bindings):
    """An explicit detector registration on each successive pre-edit mesh."""
    if not bindings:
        raise ValueError("provide consecutive bindings")
    sources = [partition(path,frame,offset,gap,include_initial=True,**b) for b in bindings]
    info = [s[1] for s in sources]
    if any(a["index"]+1!=b["index"] or a["journal_sha256"]!=b["journal_sha256"]
           for a,b in zip(info,info[1:])):
        raise ValueError("select consecutive edits in the same journal")

    def intervals():
        for stream,meta,*geometry in sources:
            for piece in stream:
                yield (*piece,meta["index"],geometry)
    return intervals(),dict(edits=info,bindings=bindings),None,None,None


def partition_inputs(path, info, routes):
    """Reopen the verified case, retaining only explicitly requested edit rows."""
    with segment_store._open(path) as db:
        db.execute("BEGIN")
        spec,key = segment_store._header(db)
        if key!=info.get("edits",[info])[0]["journal_sha256"]:
            raise ValueError("partition journal changed")
        case = dict(spec["base"])
        selected = [route for route in routes if isinstance(route,list) and route[:1]==["edits"]]
        if selected:
            total = spec.pop("count")
            expected = spec.pop("plan_sha256")
            if any(len(r)<2 or type(r[1])!=int or not 0<=r[1]<total for r in selected):
                raise ValueError("select explicit edit indices")
            indices = {r[1] for r in selected}
            chain = segment_store._digest(segment_store._dump(spec))
            case["edits"] = [None]*total
            for i in range(total):
                raw,chain = segment_store._plan(db,i,chain)
                if i in indices:
                    case["edits"][i] = json.loads(raw)
            if chain!=expected:
                raise ValueError("partition plan changed")
    return case
