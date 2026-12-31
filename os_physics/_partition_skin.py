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


def carry(old, new):
    before, after = (_skins(data,"current_m") for data in (old,new))
    original, revised = (_skins(data,"reference_m") for data in (old,new))
    search, updated = (follower_contact._search(data["patches"],data["pairs"],allow_friction=True)
                       for data in (old,new))
    if search.keys()!=updated.keys():
        raise ValueError("retain source identities across skin history")
    start = old["state"]
    split = "panels" in start
    previous = follower_contact._step(before,search,{},split=split,replay=start.get("panels"))[0]
    # Retagging a stationary skin preserves each original quadrature point,
    # including the previously split seam. Avoid re-intersecting coincident
    # panels or averaging the field over an unchanged panel.
    replay = (split and (old.get("identities") or new.get("identities"))
              and old["patches"]==new["patches"] and old["pairs"]==new["pairs"])
    current = follower_contact._step(after,updated,{},split=split,
        replay=start["panels"] if replay else None)[0]
    state = dict(time_s=start["time_s"],cumulative_slip_J=start["cumulative_slip_J"],anchors=[])
    if split:
        state["panels"] = current["panels"]
    memory = {tuple(k):v for k,v in start["anchors"]}
    wear = {tuple(k):v for k,v in start.get("wear",[])}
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
        if split:
            from . import _contact_envelope as envelope
            donors,receivers = [[s for s in out["samples"] if s["source"]==source]
                                for out in (previous,current)]
            if replay:
                rows = [{i:float(original[source]["area"][s["face"]]*s["fraction"])}
                        if a[s["face"]]==b[s["face"]] else {} for i,s in enumerate(donors)]
            else:
                rows = envelope.overlap(original[source],revised[source],
                                        start["panels"][source],current["panels"][source])
        else:
            rows = follower_remesh._overlaps(original[source],revised[source],partial=True)
            rows = [{i+lane*3*len(a):area*fraction for i,area in row.items() if a[i//3]==b[j//3]}
                    for lane,(fraction,_) in enumerate(lanes) for j,row in enumerate(rows)]
        anchors, report = follower_remesh._mixed(source,previous,current,memory,original,revised,
            before,after,search,state["time_s"],updated,keep,rows,True)
        if "wear" in state:
            if split:
                report["wear"] = envelope.carry_wear(source,original[source],donors,receivers,
                                                     rows,wear,state)
            else:
                report["wear"] = follower_remesh._wear(source,original,rows,wear,state,lanes)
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
    if memory or wear:
        raise ValueError("unmapped partition history")
    return state,reports
