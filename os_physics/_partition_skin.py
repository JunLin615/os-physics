"""Material-labelled follower histories on cut, thermally split skins."""
import json
import numpy as np

from . import follower_contact, follower_remesh
from .overlap import _array


def translate(mesh, poses):
    names = mesh["cell_bodies"]
    if set(poses)-set(names):
        raise ValueError("unknown translated body")
    offsets = _array([poses.get(name,[0,0,0]) for name in names], (len(names),3), "translation")
    cells = np.asarray(mesh["tetrahedra"])
    result = np.zeros_like(mesh["nodes_m"], dtype=float)
    result[cells] = offsets[:,None]
    if np.any(result[cells] != offsets[:,None]):
        raise ValueError("inconsistent translation of bonded nodes")
    return result


def bonded(groups, fields, x, fixed):
    # Use the mean only for the incoming static configuration before re-equilibration.
    U = np.zeros_like(x)
    count = np.zeros(len(x))
    for key, group in groups.items():
        nodes = group["nodes"]
        U[nodes] += fields[key]["displacement_m"]
        count[nodes] += 1
    U /= count[:,None]
    U.ravel()[fixed] = 0.
    return U


def tracked(labels,identities,name):
    # One scalar string per face for dormant-site matching. Encode both
    # fields even on old snapshots, where the optional identity is null.
    names = identities.get(name,[None]*len(labels))
    return [json.dumps([m,k]) for m,k in zip(labels,names,strict=True)]


def snapshot(rows, labels, ids, x, current, pairs, poses, speed, state,identities):
    result = dict(patches={name:dict(material=labels[name],
        reference_m=x[ids[tri]].tolist(),current_m=current[ids[tri]].tolist())
        for name,tri in rows.items()}, pairs=pairs, translations_m=poses,
        base_velocity_m_s=speed, state=state)
    if identities:
        result["identities"] = identities
    return result


def _skins(data, key):
    result = {}
    for name,patch in data["patches"].items():
        points = np.asarray(patch[key]).reshape(-1,3)
        skin = follower_contact._skin(np.arange(len(points)).reshape(-1,3),points,np.ones(len(points)))
        skin["material"] = tracked(patch["material"],data.get("identities",{}),name)
        result[name] = skin
    return result


def _chart(skin, axis, origin):
    """Trace a single-valued graph along material columns onto a common plane."""
    from .field_store import _box_index
    from .overlap import _clip
    n = np.linalg.norm(axis)
    if not 0<n<np.inf:
        raise ValueError("nonzero history axis required")
    normal = np.array(axis)/n
    if np.any(skin["n"] @ normal <= 1e-8):
        raise ValueError("history axis must face outward on the whole patch")
    u = np.cross(normal,np.eye(3)[np.argmin(abs(normal))])
    u /= np.linalg.norm(u)
    xyz = (skin["x"]-origin) @ np.stack([u,np.cross(normal,u),normal]).T
    xyz[:,2] = 0.
    graph = follower_contact._skin(skin["rows"],xyz,skin["t"])
    graph["material"] = skin["material"]
    # Strict 3D box intersections would reject every planar candidate.
    candidates = _box_index(graph["lo"][:,:2],graph["hi"][:,:2])
    for i,t in enumerate(graph["tri"]):
        for j in candidates(graph["lo"][i,:2],graph["hi"][i,:2]):
            if j>=i:
                continue
            area = sum(a for a,_ in _clip(t[:,:2],graph["tri"][j,:,:2]))
            if area>1e-8*min(graph["area"][i],graph["area"][j]):
                raise ValueError("ambiguous history axis, overlapping projected faces")
    return graph


def _atlas(skin, axes, identities, origins):
    """Flatten independent patches in disjoint planes, keeping face order."""
    if set(identities)!=set(axes):
        raise ValueError("missing or new identity across multi-axis retreat")
    # _skins gives every triangle its own three reference nodes, so seams
    # can be opened without moving a neighbouring patch.
    xyz = np.empty_like(skin["x"])
    for level,key in enumerate(sorted(axes)):
        index = np.flatnonzero(np.asarray(identities)==key)
        rows = skin["rows"][index]
        points = skin["x"][rows].reshape(-1,3)
        subset = follower_contact._skin(np.arange(len(points)).reshape(-1,3),
                                        points,np.ones(len(points)))
        subset["material"] = [skin["material"][i] for i in index]
        origin = origins.setdefault(key,points[0])
        graph = _chart(subset,axes[key],origin)
        # Only x,y enter each overlap. The third coordinate is a chart
        # index, separated well beyond the coplanarity tolerance.
        xyz[rows] = graph["tri"]
        xyz[rows,2] = level
    graph = follower_contact._skin(skin["rows"],xyz,skin["t"])
    graph["material"] = skin["material"]
    return graph


def _routes(source,old,new,original,search,start,rows,paths,wear,heat):
    """Resolve the donor ledger by both source facets and both partners."""
    donors,receivers = [[s for s in out["samples"] if s["source"]==source]
                        for out in (old,new)]
    springs = {tuple(k):v for k,v in start["anchors"]}
    output = {}
    left = np.ones(len(donors))

    def book(i,j,fraction):
        a = donors[i]
        key = source,a["face"],a["quadrature"]
        anchor = springs.get(key)
        body = anchor["target"] if anchor else a["target"]
        face = anchor["face"] if anchor else a.get("target_face")
        b = receivers[j] if j is not None else {}
        route = (a["face"],body,face,b.get("face"),b.get("target"),b.get("target_face"))
        if route not in output:
            output[route] = dict(old=list(route[:3]),new=list(route[3:]),
                reference_m2=0.,slip_J=0.,wear_m3=0.,source_J=0.,target_J=0.,
                carried_spring_J=0.,discarded_spring_J=0.)
        entry = output[route]
        entry["reference_m2"] += full[i]*fraction
        for table,names in ((wear,("slip_J","wear_m3")),(heat,("source_J","target_J"))):
            if key in table:
                for name,value in zip(names,table[key],strict=True):
                    entry[name] += fraction*value
        if key not in wear and key in heat:
            entry["slip_J"] += fraction*sum(heat[key])
        if anchor:
            vector = np.asarray(anchor["elastic_m"])
            stiffness = search[source][body]["friction"]["kt_Pa_m"]
            name = "carried_spring_J" if (i,j) in paths else "discarded_spring_J"
            entry[name] += float(.5*fraction*a["area_m2"]*stiffness*(vector @ vector))

    full = [float(original[source]["area"][s["face"]]*
                  s.get("fraction",s.get("area_fraction",1.)/3)) for s in donors]
    for j,row in enumerate(rows):
        for i,amount in row.items():
            fraction = amount/full[i]
            left[i] -= fraction
            book(i,j,fraction)
    for i,fraction in enumerate(left):
        if fraction>0:
            book(i,None,float(fraction))
    return list(output.values())


def carry(old, new, axes=None):
    before, after = (_skins(data,"current_m") for data in (old,new))
    original, revised = (_skins(data,"reference_m") for data in (old,new))
    radial = {body:chart["origin_m"] for body,chart in old.get("columns",{}).items()
              if "origin_m" in chart and body not in (axes or {})}
    charts = {body:dict(origin_m=origin,before_m2=original[body]["area"].tolist(),
                       after_m2=revised[body]["area"].tolist()) for body,origin in radial.items()}
    for name,axis in (axes or {}).items():
        if name not in original:
            raise ValueError("history axis requires an old patch")
        origin = original[name]["x"][0]
        charts[name] = dict(before_m2=original[name]["area"].tolist(),
                            after_m2=revised[name]["area"].tolist(),axis=axis)
        origins = {}
        for data,table,side in ((old,original,"before"),(new,revised,"after")):
            if isinstance(axis,dict):
                labels = data.get("identities",{}).get(name,[])
                table[name] = _atlas(table[name],axis,labels,origins)
                charts[name][side+"_identities"] = labels
                charts[name][side+"_projected_m2"] = table[name]["area"].tolist()
            else:
                table[name] = _chart(table[name],axis,origin)
    for body,indices in new.get("renewed_faces",{}).items():
        for i in indices:
            revised[body]["material"][i] = "renewed"
    for body,material in old.get("replaced",[]):
        if body in original:
            for i,label in enumerate(old["patches"][body]["material"]):
                if label==material:
                    original[body]["material"][i] = "removed"
    search, updated = (follower_contact._search(data["patches"],data["pairs"],allow_friction=True)
                       for data in (old,new))
    if search.keys()!=updated.keys():
        raise ValueError("retain source identities across skin history")
    start = old["state"]
    split = "panels" in start
    # A pass may stop on a projection edge, gap zero or a partner tie.
    # The stored anchors belong to the incoming branch with span pressure.
    projection = None
    if "last_windows" in old:
        projection = ({tuple(site):window for site,window in old["last_windows"]},None)
    previous = follower_contact._step(before,search,{},split=split,
                                      replay=start.get("panels"),projection=projection)[0]
    # Retagging a stationary skin preserves each original quadrature point,
    # including the previously split seam. Avoid re-intersecting coincident
    # panels or averaging the field over an unchanged panel.
    replay = (split and (old.get("identities") or new.get("identities") or new.get("renewed_faces"))
              and old["patches"]==new["patches"] and old["pairs"]==new["pairs"])
    # A fixed source partition with moving or replaced partners can refine
    # each prior panel directly. Use its local coordinates even on thin seams.
    refine = split and not replay and not axes and not radial and all(
        old["patches"][k]["reference_m"]==new["patches"][k]["reference_m"] for k in search)
    # Preserve the initial dyadic floor on *receiver* triangles before
    # intersecting donors. Their connectivity and local numbering may differ.
    levels = old.get("front_levels",0)
    seeds = start["panels"] if refine else None
    limit = old.get("front_seed")
    if (levels or limit) and not (replay or refine):
        from ._partition_front import seed
        reference = {k:new["patches"][k]["reference_m"] for k in updated}
        seeds = seed({k:after[k]["rows"] for k in updated},updated,levels,reference,limit)
    current = follower_contact._step(after,updated,{},split=split,
        replay=start["panels"] if replay else None,
        seed_panels=seeds)[0]
    state = dict(time_s=start["time_s"],cumulative_slip_J=start["cumulative_slip_J"],anchors=[])
    if split:
        state["panels"] = current["panels"]
    memory = {tuple(k):v for k,v in start["anchors"]}
    wear = {tuple(k):v for k,v in start.get("wear",[])}
    heat = {tuple(k):v for k,v in start.get("heat",[])}
    if "heat" in start:
        state["heat"] = []
    if "wear" in start:
        state["wear"] = []
    keep = before.keys() & after.keys()
    reports = {}
    for source,options in search.items():
        if ({k:v.get("area_fraction") for k,v in options.items()} !=
                {k:v.get("area_fraction") for k,v in updated[source].items()}
                and any("area_fraction" in v for v in (*options.values(),*updated[source].values()))):
            raise ValueError("retain partner fractions across edits")
        lanes = follower_contact._lanes(options)
        a,b = original[source]["material"],revised[source]["material"]
        receiver_rows = None
        if split:
            from . import _contact_envelope as envelope
            donors,receivers = [[s for s in out["samples"] if s["source"]==source]
                                for out in (previous,current)]
        if source in radial:
            from ._partition_radial import overlap
            rows,receiver_rows = overlap(original[source],revised[source],radial[source],lanes,
                start.get("panels",{}).get(source),current.get("panels",{}).get(source))
        elif split:
            if replay:
                rows = [{i:float(original[source]["area"][s["face"]]*s["fraction"])}
                        if a[s["face"]]==b[s["face"]] else {} for i,s in enumerate(donors)]
            elif refine:
                rows = []
                index = {(s["face"],s["quadrature"]):i for i,s in enumerate(donors)}
                for s in receivers:
                    parent,local,ratio = s["_parent"]
                    face,q = s["face"],s["quadrature"]%6
                    if a[face]!=b[face]:
                        rows.append({})
                        continue
                    i = index[face,6*parent+q]
                    # Preserve an unchanged site's value exactly. A split
                    # panel distributes the parent's integrated amounts to
                    # each child in proportion to its local area.
                    area = float(original[source]["area"][face]*donors[i]["fraction"]*ratio)
                    if ratio==1 and np.array_equal(local,envelope.SITES[q]):
                        rows.append({i:area})
                    else:
                        rows.append({index[face,6*parent+k]:float(area*w)
                                     for k,w in enumerate(envelope.WEIGHTS)})
            else:
                rows = envelope.overlap(original[source],revised[source],
                                        start["panels"][source],current["panels"][source])
        else:
            rows = follower_remesh._overlaps(original[source],revised[source],partial=True)
            rows = [{i+lane*3*len(a):area*fraction for i,area in row.items() if a[i//3]==b[j//3]}
                    for lane,(fraction,_) in enumerate(lanes) for j,row in enumerate(rows)]
        paths = set()
        anchors, report = follower_remesh._mixed(source,previous,current,memory,original,revised,
            before,after,search,state["time_s"],updated,keep,rows,True,receiver_rows,paths)
        if levels or limit:
            report["refinement"] = dict(front_levels=levels,
                method="replay" if replay else "subdivide" if refine else "reseed",
                donor_panels=[len(p) for p in start["panels"][source]],
                receiver_panels=[len(p) for p in current["panels"][source]])
        if limit:
            report["refinement"]["front_seed"] = dict(limit)
        report["routes"] = _routes(source,previous,current,original,search,start,rows,paths,wear,heat)
        if source in charts:
            chart = charts[source]
            chart["parent_faces"] = [{} for _ in b]
            for j,row in enumerate(rows):
                index = receivers[j]["face"] if split else (j//3)%len(b)
                parents = chart["parent_faces"][index]
                for i,area in row.items():
                    parent = str(donors[i]["face"] if split else (i//3)%len(a))
                    parents[parent] = parents.get(parent,0.)+area
            report["chart"] = chart
        for field,table in (("wear",wear),("heat",heat)):
            if field not in state:
                continue
            # Both pairs are extensive amounts bound to source quadrature.
            out = dict(wear=state[field])
            if split:
                sums = envelope.carry_wear(source,original[source],donors,receivers,rows,table,out)
            else:
                sums = follower_remesh._wear(source,original,rows,table,out,lanes)
            report[field] = sums if field=="wear" else {
                k:dict(source_J=v["slip_J"],target_J=v["wear_m3"]) for k,v in sums.items()}
        state["anchors"].extend(anchors)
        report["materials"] = {}
        for j,site in enumerate(report["sites"]):
            index = receivers[j]["face"] if split else (j//3)%len(b)
            label = new["patches"][source]["material"][index]
            groups = [report["materials"].setdefault(label,dict.fromkeys(site,0.))]
            if source in new.get("identities",{}):
                name = new["identities"][source][index]
                groups.append(report.setdefault("identities",{}).setdefault(name,dict.fromkeys(site,0.)))
            for totals in groups:
                for key,value in site.items():
                    totals[key] += value
        reports[source] = report
    if memory or wear or heat:
        raise ValueError("unmapped partition history")
    return state,reports
