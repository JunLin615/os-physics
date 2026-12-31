"""Change P1 partitions of tracked follower solids at a loaded restart."""
import argparse
import json

import numpy as np

from . import follower_contact, follower_solid, gmsh, rebuild_p1
from ._face_projection import project
from .follower_friction import _axes
from .follower_edit import _skin, prepare
from .overlap import TRIANGLE_RULE


def _samples(patch):
    return (TRIANGLE_RULE @ patch["tri"]).reshape(-1,3), np.repeat(patch["area"]/3,3)


def _resultant(rows, shear):
    if not rows:
        return dict(force_N=[0.]*3,moment_Nm=[0.]*3)
    x = np.array([s["point_m"] for s in rows])
    f = shear*np.array([s["area_m2"] for s in rows])[:, None]
    return dict(force_N=f.sum(axis=0).tolist(), moment_Nm=np.cross(x,f).sum(axis=0).tolist())


def _carry(source, old, new, memory, original, revised, before, after, search, time):
    # Limit this projection to a single pressed partner over the entire source.
    a, b = [[s for s in contact["samples"] if s["source"] == source] for contact in (old,new)]
    partners = {s["target"] for s in a+b}
    if len(partners)!=1 or any(s.get("pressure_Pa",0.) <= 0 for s in a+b):
        raise ValueError("need one fully pressed partner per friction source on both partitions")
    target, = partners
    law = search[source][target].get("friction")
    if law is None:
        raise ValueError("need an active friction pair")
    kt = law["kt_Pa_m"]
    fields = []
    for s in a:
        key = source,s["face"],s["quadrature"]
        anchor = memory.pop(key, None)
        if not anchor or not anchor["active"] or anchor["target"] != target:
            raise ValueError("need active matching anchors")
        elastic = anchor["elastic_m"] @ _axes(before[target], anchor["face"])
        fields.append([*elastic, s["pressure_Pa"], *(-kt*elastic)])
    fields = np.array(fields)
    normal = original[source]["n"][0]
    mapped, report = project(*_samples(original[source]), *_samples(revised[source]),
                             normal, fields, law["mu"])
    anchors, shear = [], []
    for s, r in zip(b, mapped, strict=True):
        i = s["target_face"]
        axes = _axes(after[target], i)
        local = axes @ r[:3]
        limit = law["mu"]*s["pressure_Pa"]/kt
        if np.linalg.norm(local)>limit:
            local *= limit/np.linalg.norm(local)
        anchors.append([[source,s["face"],s["quadrature"]],
                        dict(active=True, target=target, face=i, shape=s["target_shape"],
                             time_s=time, elastic_m=local.tolist())])
        shear.append(-kt*local @ axes)
    report.update(target=target, before=_resultant(a, fields[:,4:]),
                  after=_resultant(b, np.array(shear)), projected_Pa=mapped[:,3:].tolist(),
                  pressure_Pa=[s["pressure_Pa"] for s in b], shear_Pa=np.array(shear).tolist())
    return anchors, report


def _overlaps(old, new, partial=False):
    """Intersect median regions on co-oriented, coplanar pairs of facets."""
    from .field_store import _box_index
    from .overlap import _clip

    def pieces(tri):
        center = np.broadcast_to(tri.mean(axis=0), tri.shape)
        return np.stack([np.stack([tri, (tri+np.roll(tri,k,axis=0))/2, center],axis=1)
                         for k in (-1,1)],axis=1).reshape(-1,3,2)

    rows = [{} for _ in range(3*len(new["tri"]))]
    total = np.zeros(3*len(old["tri"]))
    candidates = _box_index(old["lo"], old["hi"])
    for j,tri in enumerate(new["tri"]):
        axes = _axes(new,j)
        b = pieces((tri-tri[0]) @ axes.T)
        for i in candidates(new["lo"][j]-1e-10,new["hi"][j]+1e-10):
            x = old["tri"][i]-tri[0]
            if old["n"][i] @ new["n"][j] < 1-1e-10 or np.max(abs(x @ new["n"][j])) > 1e-10:
                continue
            a = pieces(x @ axes.T)
            for p,src in enumerate(a):
                for q,dst in enumerate(b):
                    area = sum(s for s,_ in _clip(src,dst))
                    if area > 0:
                        row = rows[3*j+q//2]
                        key = 3*i+p//2
                        row[key] = row.get(key,0.) + float(area)
                        total[key] += area
    for sums, patch in ((total,old), ([sum(r.values()) for r in rows],new)):
        full = np.repeat(patch["area"]/3,3)
        if np.any(np.asarray(sums) > (1+1e-8)*full):
            raise ValueError("excess median region coverage")
        if not partial and not np.allclose(sums,full,atol=0,rtol=1e-8):
            raise ValueError("incomplete median region coverage")
    return rows


def _dormant_site(anchor, original, revised, missing_ok=False):
    """Keep a target material point even when the source has left the target."""
    name = anchor["target"]
    point = anchor["shape"] @ original[name]["tri"][anchor["face"]]
    mesh = revised[name]
    delta = point-mesh["tri"][:,0]
    gaps = abs(np.einsum("ij,ij->i",delta,mesh["n"]))
    uv = np.einsum("ij,ijk->ik",delta,mesh["dual"])
    shape = np.column_stack([1-uv.sum(axis=1),uv])
    candidates = np.flatnonzero((gaps <= 1e-10) & (shape.min(axis=1) >= -1e-10))
    if "material" in mesh:
        label = original[name]["material"][anchor["face"]]
        candidates = candidates[np.asarray(mesh["material"])[candidates]==label]
    if missing_ok:
        normal = original[name]["n"][anchor["face"]]
        candidates = candidates[mesh["n"][candidates] @ normal > 1-1e-10]
        if not len(candidates):
            return None
    if not len(candidates):
        raise ValueError("dormant target anchor outside rebuilt skin")
    i = int(candidates[np.argmin(gaps[candidates])])
    v = np.maximum(shape[i],0.)
    return i, (v/v.sum()).tolist()


def _mixed(source, old, new, memory, original, revised, before, after, search, time,
           updated, keep, rows, edit, receiver_rows=None, paths=None):
    a, b = [[s for s in contact["samples"] if s["source"] == source] for contact in (old,new)]
    laws, next_laws = [{k:v["friction"] for k,v in table.get(source,{}).items() if "friction" in v}
                       for table in (search,updated)]
    prior, sites = [], {}
    left, right = np.zeros((len(a),3)), np.zeros((len(b),3))
    def reference_area(samples, parts):
        return np.array([parts[source]["area"][s["face"]]*s.get("fraction",s.get("area_fraction",1.)/3)
                         for s in samples])
    area_a, area_b = reference_area(a,original),reference_area(b,revised)
    spring = np.zeros(len(a))
    decay = np.ones(len(a))
    for i,s in enumerate(a):
        anchor = memory.pop((source,s["face"],s["quadrature"]),None)
        active = s["target"] in laws and s.get("pressure_Pa",0.) > 0
        if (active != bool(anchor and anchor["active"])
                or anchor and (anchor["target"] not in laws or not 0 <= anchor["time_s"] <= time
                               or s["target"] not in (None,anchor["target"]))):
            raise ValueError("inconsistent friction history")
        prior.append(anchor)
        if not anchor:
            continue
        target = anchor["target"]
        law = laws[target]
        vector = anchor["elastic_m"] @ _axes(before[target],anchor["face"])
        spring[i] = .5*law["kt_Pa_m"]*s["area_m2"]*(vector @ vector)
        if active:
            left[i] = -law["kt_Pa_m"]*vector
        else:
            rate = law.get("reentry_rate_per_s")
            if rate is None:
                continue
            decay[i] = np.exp(-rate*(time-anchor["time_s"]))
        if target in keep and law == next_laws.get(target):
            site = _dormant_site(anchor,original,revised,missing_ok=edit)
            if site is not None:
                sites[i] = site
    anchors = []
    carried = np.zeros(len(a))
    normal_area = np.zeros(len(a))
    weights = np.zeros(len(b))
    unseeded = projected = 0.
    for j,(s,row) in enumerate(zip(b,rows,strict=True)):
        received = receiver_rows[j] if receiver_rows is not None else row
        target = s["target"]
        if target in keep:
            # A surviving old anchor cannot seed a newly cut target surface.
            receiver = dict(target=target,face=s["target_face"],shape=s["target_shape"])
            if edit and _dormant_site(receiver,revised,original,missing_ok=True) is None:
                row = received = {}
            for i,area in row.items():
                if a[i]["target"]==target:
                    previous = dict(target=target,face=a[i]["target_face"],shape=a[i]["target_shape"])
                    if not edit or _dormant_site(previous,original,revised,missing_ok=True) is not None:
                        normal_area[i] += area
        if target is None:
            shares = {}
            for i,area in row.items():
                if i in sites:
                    name = prior[i]["target"]
                    shares[name] = shares.get(name,0.)+area
            target = max(sorted(shares),key=shares.get,default=None)
        active = target in next_laws and s.get("pressure_Pa",0.) > 0
        elastic = np.zeros(3)
        donor = None
        for i,area in row.items():
            anchor = prior[i]
            if i not in sites or anchor["target"] != target:
                continue
            if (s["target"] is not None and "material" in revised[target] and
                    original[target]["material"][anchor["face"]] !=
                    revised[target]["material"][s["target_face"]]):
                continue
            if donor is None or received[i] > received[donor]:
                donor = i
            elastic += received[i]*decay[i]*(anchor["elastic_m"] @ _axes(before[target],anchor["face"]))
            weights[j] += received[i]
            carried[i] += area
            if paths is not None:
                paths.add((i,j))
        if active:
            unseeded += max(0.,area_b[j]-weights[j])
            face, shape = s["target_face"],s["target_shape"]
        elif donor is not None:
            face, shape = sites[donor]
        else:
            continue
        axes = _axes(after[target],face)
        local = axes @ elastic/area_b[j]
        law = next_laws[target]
        if active:
            limit = law["mu"]*s["pressure_Pa"]/law["kt_Pa_m"]
            length = np.linalg.norm(local)
            if length > limit:
                local *= limit/length
            right[j] = -law["kt_Pa_m"]*local @ axes
        projected += .5*law["kt_Pa_m"]*s["area_m2"]*(local @ local)
        anchors.append([[source,s["face"],s["quadrature"]],
                        dict(active=active,target=target,face=face,shape=shape,
                             time_s=time,elastic_m=local.tolist())])

    def summary(samples, shear, table):
        report = _resultant(samples,shear)
        report["unmapped_m2"] = sum(s["area_m2"] for s in samples if s["target"] is None)
        report["partners"] = {}
        for target in table.get(source,{}):
            mask = np.array([s["target"]==target for s in samples])
            report["partners"][target] = dict(
                _resultant(samples,shear*mask[:,None]),
                pressed_m2=sum(s["area_m2"] for s in samples
                               if s["target"]==target and s["pressure_Pa"]>0))
        return report

    def pressure(samples):
        return np.asarray([np.asarray(s.get("force_N",[0.]*3))/s["area_m2"]
                           for s in samples]).reshape(-1,3)

    fraction = np.minimum(carried/area_a,1.)
    total = left+pressure(a)
    surviving = left*fraction[:,None]+pressure(a)*np.minimum(normal_area/area_a,1.)[:,None]
    combined = dict(before=_resultant(a,total), retained=_resultant(a,surviving),
                    lost=_resultant(a,total-surviving), after=_resultant(b,right+pressure(b)))
    retained = spring @ (fraction*decay**2)
    return anchors,dict(combined=combined,before=summary(a,left,search),after=summary(b,right,updated),
        retained=_resultant(a,left*fraction[:,None]), lost=_resultant(a,left*(1-fraction[:,None])),
        spring_before_J=float(spring.sum()), discarded_J=float(spring @ (1-fraction)),
        relaxation_J=float(spring @ (fraction*(1-decay**2))), spring_after_J=float(projected),
        projection_change_J=float(projected-retained), carried_reference_m2=float(carried.sum()),
        discarded_reference_m2=float(np.maximum(area_a-carried,0.)[[bool(v) for v in prior]].sum()),
        fresh_pressed_reference_m2=float(unseeded), shear_Pa=right.tolist(),
        sites=[dict(reference_m2=float(area), overlap_m2=sum(row.values()), carried_m2=float(w))
               for area,row,w in zip(area_b,rows if receiver_rows is None else receiver_rows,weights)])


def _wear(source, original, rows, wear, state, lanes):
    count = len(original[source]["tri"])*3 if source in original else 0
    values = np.zeros((count*len(lanes),2))
    for lane in range(len(lanes)):
        for i in range(count):
            values[lane*count+i] = wear.pop((source,i//3,i%3+3*lane), [0.,0.])
    if not np.isfinite(values).all() or np.any(values < 0):
        raise ValueError("invalid wear history")
    carried = np.zeros((len(rows),2))
    for j,row in enumerate(rows):
        lane,k = divmod(j,len(rows)//len(lanes))
        for i,area in row.items():
            full = original[source]["area"][(i%count)//3]*lanes[lane][0]/3
            carried[j] += values[i]*(area/full)
        if carried[j].any():
            state["wear"].append([[source,k//3,k%3+3*lane],carried[j].tolist()])
    before, after = values.sum(axis=0), carried.sum(axis=0)
    return {k:dict(slip_J=float(v[0]),wear_m3=float(v[1]))
            for k,v in (("before",before),("retained",after),("removed",before-after))}


def _fixed(geometry,rebuilt,bodies,restart):
    old, new, original, revised, reports = {}, {}, {}, {}, {}
    output = {}
    offset = 0
    t, u = [], []
    for name in sorted(bodies):
        spec = bodies[name]
        a,b = [gmsh.read(**g["bodies"][name]["mesh"]) for g in (geometry, rebuilt)]
        if a["frame"] != b["frame"] or b["frame"] != geometry["frame"]:
            raise ValueError("inconsistent body frame")
        # Only labels that enter the contact and restraint model must survive.
        labels = set(spec["skin"]) | set(spec["fixed_axes"])
        for mesh in (a,b):
            mesh["faces"] = {k:mesh["faces"][k] for k in sorted(labels)}
        ids = slice(offset, offset+len(a["nodes_m"]))
        offset = ids.stop
        temperature = restart["temperature_K"][ids]
        displacement = restart["displacement_m"][ids]
        pose = restart["poses"][name]
        result = reports[name] = rebuild_p1.solve(reference=a, rebuilt=b,
            temperature_K=temperature, displacement_m=displacement, reference_K=spec["reference_K"],
            capacity_J_m3K=dict.fromkeys(a["cell_regions"], spec["capacity_J_m3K"]))
        mapped = np.array(result["displacement_m"])
        for key, axes in spec["fixed_axes"].items():
            mapped[np.ix_(b["node_sets"][key],axes)] = 0.
        result["displacement_m"] = mapped.tolist()
        old[name], original[name] = _skin(a,spec,pose,displacement,temperature)
        new[name], revised[name] = _skin(b,spec,pose,mapped,result["initial_K"])
        output[name] = dict(spec, initial_K=result["initial_K"])
        t.extend(result["initial_K"])
        u.extend(mapped.tolist())
    return old, original, new, revised, reports, output, t, u


def remesh(*, geometry, rebuilt, bodies, pairs, restart, controls=None, mixed=False, edit=None):
    """Return a tracked solve input (add steps) with coverage and traction diagnostics."""
    if type(mixed) is not bool or edit is not None and not mixed:
        raise ValueError("mixed must be boolean and true for edits")
    if (restart["model"] != follower_solid._digest(geometry,bodies,pairs,controls,True)
            or geometry["frame"]!=rebuilt["frame"]
            or edit is None and bodies.keys()!=rebuilt["bodies"].keys()):
        raise ValueError("check tracked restart model, frame and body names")
    search = follower_contact._search(bodies,pairs,allow_friction=True)
    if any("friction" in pair for pair in pairs) and not {"anchors","cumulative_slip_J"} <= restart.keys():
        raise ValueError("missing friction history")
    if edit is not None:
        old, original, new, revised, reports, output, poses, t, u, keep = prepare(
            geometry,rebuilt,bodies,restart,**edit)
        pairs = edit["pairs"]
    else:
        old, original, new, revised, reports, output, t, u = _fixed(geometry,rebuilt,bodies,restart)
        keep, poses = set(bodies), restart["poses"]
    updated = follower_contact._search(output,pairs,allow_friction=True)
    previous = follower_contact._step(old,search,{})[0]
    current = follower_contact._step(new,updated,{})[0]
    state = dict(model=follower_solid._digest(rebuilt,output,pairs,controls,True),
                 poses=poses, time_s=restart["time_s"], temperature_K=t,
                 displacement_m=u, sites=follower_solid._sites(dict(contact=current)))
    state["partners"] = [r[:5] for r in state["sites"]]
    traction = {}
    if mixed or "anchors" in restart or any("friction" in pair for pair in pairs):
        memory = {tuple(k):v for k,v in restart.get("anchors",[])}
        wear = {tuple(k):v for k,v in restart.get("wear",[])}
        if len(memory)!=len(restart.get("anchors",[])) or len(wear)!=len(restart.get("wear",[])):
            raise ValueError("duplicate friction history")
        if "anchors" in restart or any("friction" in pair for pair in pairs):
            state.update(cumulative_slip_J=restart.get("cumulative_slip_J",0.), anchors=[])
        if "wear" in restart:
            state["wear"] = []
        for source in sorted(search.keys() | updated.keys() | {k[0] for k in wear}):
            friction = any("friction" in v for table in (search,updated)
                           for v in table.get(source,{}).values())
            if not mixed and not friction and not any(k[0]==source for k in wear):
                continue
            options = search.get(source,{})
            changed = updated.get(source,{})
            lanes = follower_contact._lanes(options or changed)
            if any("area_fraction" in law for law in (*options.values(),*changed.values())):
                if not mixed or (source in keep and options and not changed) or (options and changed and
                        {k:v.get("area_fraction") for k,v in options.items()} !=
                        {k:v.get("area_fraction") for k,v in changed.items()}):
                    raise ValueError("use mixed transfer and retain partner fractions")
            args = source,previous,current,memory,original,revised,old,new,search,state["time_s"]
            if mixed or "wear" in restart:
                rows = ([{} for _ in range(3*len(revised[source]["tri"]))] if source in revised else [])
                if source in keep:
                    rows = _overlaps(original[source],revised[source],edit is not None)
                if len(lanes)>1:
                    count = 3*len(original[source]["tri"]) if source in original else 0
                    rows = [{i+lane*count:area*fraction for i,area in row.items()}
                            for lane,(fraction,_) in enumerate(lanes) for row in rows]
            if mixed:
                active_rows = rows if source in search else [{} for _ in rows]
                if source not in updated:
                    active_rows = []
                anchors, report = _mixed(*args,updated,keep,active_rows,edit is not None)
            elif friction:
                anchors, report = _carry(*args)
            else:
                anchors, report = [], {}
            if "wear" in state:
                report["wear"] = _wear(source,original,rows,wear,state,lanes)
            traction[source] = report
            if anchors:
                state["anchors"].extend(anchors)
        if memory or wear:
            raise ValueError("unmapped history")
    job = dict(geometry=rebuilt,bodies=output,pairs=pairs,restart=state,
               track_motion=True,controls=controls)
    result = dict(job=job, transfer=reports, traction=traction)
    if mixed:
        tracked = sum(v.get("wear",{}).get("before",{}).get("slip_J",0.) for v in traction.values())
        retained = sum(v.get("wear",{}).get("retained",{}).get("slip_J",0.) for v in traction.values())
        result["ledger"] = dict(located_before_J=tracked, located_after_J=retained,
            removed_slip_J=tracked-retained,
            unlocated_after_J=state.get("cumulative_slip_J",0.)-retained,
            cumulative_slip_J=state.get("cumulative_slip_J",0.),
            unlocated_slip_J=state.get("cumulative_slip_J",0.)-tracked,
            transfer_slip_J=0., friction_J=dict.fromkeys(output,0.))
    return result


def from_archive(path,index,*,rebuilt,edit=None):
    """Branch from a verified accepted state, without inheriting the old schedule."""
    from .segment_store import _open, _header, _saved
    if type(index) is not int or index < 0:
        raise ValueError("use a nonnegative accepted index")
    with _open(path) as db:
        spec,key = _header(db)
        if spec["analysis"] != "follower_stream":
            raise ValueError("expected follower_stream")
        record = _saved(db,key,index)["result"]
    base = spec["base"]
    result = remesh(geometry=base["geometry"],bodies=base["bodies"],pairs=base["pairs"],
                    controls=base.get("controls"), restart=record["restart"], rebuilt=rebuilt,
                    mixed=True, edit=edit)
    result["archive"] = dict(index=index,journal_sha256=key,revision=spec["revision"],
                             source=spec["source"],command=record["command"])
    return result


def solve(*, geometry, rebuilt, bodies, pairs, before, after, controls=None, mixed=False, edit=None):
    """Advance to a mesh change, project committed fields, then resume on the new mesh."""
    base = dict(geometry=geometry,bodies=bodies,pairs=pairs,controls=controls)
    start = follower_solid.solve(**base,steps=before,track_motion=True)
    mapping = remesh(**base,edit=edit,mixed=mixed,rebuilt=rebuilt,restart=start["restart"])
    end = follower_solid.solve(**mapping["job"],steps=after)
    return dict(before=start,mapping=mapping,after=end)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=argparse.FileType("r", encoding="utf-8"))
    print(json.dumps(remesh(**json.load(parser.parse_args().job)), allow_nan=False))
