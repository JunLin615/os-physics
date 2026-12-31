"""Change P1 partitions of tracked follower solids at a loaded restart."""
import argparse
import json

import numpy as np

from . import follower_contact, follower_solid, gmsh, rebuild_p1
from ._face_projection import project
from .follower_friction import _axes
from .overlap import TRIANGLE_RULE


def _skin(mesh, spec, pose, u, t):
    ids = np.array([tri for name in spec["skin"] for tri in mesh["faces"][name]])
    x = np.array(mesh["nodes_m"])
    current = (x+u) @ np.array(pose["rotation"]).T + pose["translation_m"]
    return follower_contact._skin(ids, current, t), follower_contact._skin(ids, x, t)


def _samples(patch):
    return (TRIANGLE_RULE @ patch["tri"]).reshape(-1,3), np.repeat(patch["area"]/3,3)


def _resultant(rows, shear):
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


def _overlaps(old, new):
    """Intersect equal-area median regions of source quadrature sites."""
    from .overlap import _clip, _pairs
    origin, normal = old["tri"][0, 0], old["n"][0]
    axes = _axes(old, 0)

    def pieces(patch):
        x = patch["tri"] - origin
        if np.max(abs(x @ normal)) > 1e-10:
            raise ValueError("mixed transfer requires coplanar reference source triangles")
        tri = x @ axes.T
        center = np.broadcast_to(tri.mean(axis=1, keepdims=True), tri.shape)
        return np.stack([np.stack([tri, (tri+np.roll(tri,k,axis=1))/2, center],axis=2)
                         for k in (-1,1)],axis=2).reshape(-1,3,2)

    a, b = pieces(old), pieces(new)
    rows = [{} for _ in range(len(b)//2)]
    total = np.zeros(len(a)//2)
    for i,j in _pairs(a,b):
        area = sum(s for s,_ in _clip(a[i],b[j]))
        if area > 0:
            row = rows[j//2]
            row[i//2] = row.get(i//2,0.) + float(area)
            total[i//2] += area
    for sums, patch in ((total,old), ([sum(r.values()) for r in rows],new)):
        if not np.allclose(sums, np.repeat(patch["area"]/3,3), atol=0,rtol=1e-8):
            raise ValueError("incomplete median region coverage")
    return rows


def _dormant_site(anchor, original, revised):
    """Keep a target material point even when the source has left the target."""
    name = anchor["target"]
    point = anchor["shape"] @ original[name]["tri"][anchor["face"]]
    mesh = revised[name]
    delta = point-mesh["tri"][:,0]
    gaps = abs(np.einsum("ij,ij->i",delta,mesh["n"]))
    uv = np.einsum("ij,ijk->ik",delta,mesh["dual"])
    shape = np.column_stack([1-uv.sum(axis=1),uv])
    candidates = np.flatnonzero((gaps <= 1e-10) & (shape.min(axis=1) >= -1e-10))
    if not len(candidates):
        raise ValueError("dormant target anchor outside rebuilt skin")
    i = int(candidates[np.argmin(gaps[candidates])])
    v = np.maximum(shape[i],0.)
    return i, (v/v.sum()).tolist()


def _mixed(source, old, new, memory, original, revised, before, after, search, time):
    a, b = [[s for s in contact["samples"] if s["source"] == source] for contact in (old,new)]
    laws = {k:v["friction"] for k,v in search[source].items() if "friction" in v}
    prior = []
    left, right = np.zeros((len(a),3)), np.zeros((len(b),3))
    for i,s in enumerate(a):
        anchor = memory.pop((source,s["face"],s["quadrature"]),None)
        active = s["target"] in laws and s.get("pressure_Pa",0.) > 0
        if (active != bool(anchor and anchor["active"])
                or anchor and (anchor["target"] not in laws or not 0 <= anchor["time_s"] <= time
                               or s["target"] not in (None,anchor["target"]))):
            raise ValueError("inconsistent friction history")
        if active:
            target = s["target"]
            left[i] = -laws[target]["kt_Pa_m"]*np.array(anchor["elastic_m"]) @ _axes(
                before[target],anchor["face"])
        prior.append(anchor)
    anchors = []
    retained = dropped = unseeded = 0.
    for j,(s,row) in enumerate(zip(b,_overlaps(original[source],revised[source]),strict=True)):
        target = s["target"]
        if target is None:
            # Only one dormant spring fits a restart site. Keep the largest partner share.
            shares = {}
            for i,area in row.items():
                if prior[i]:
                    name = prior[i]["target"]
                    shares[name] = shares.get(name,0.)+area
            target = max(sorted(shares),key=shares.get,default=None)
        active = target in laws and s.get("pressure_Pa",0.) > 0
        elastic = np.zeros(3)
        donor = None
        weight = 0.
        for i,area in row.items():
            anchor = prior[i]
            if not anchor:
                continue
            rate = laws[anchor["target"]].get("reentry_rate_per_s")
            if anchor["target"] != target or (not anchor["active"] and rate is None):
                dropped += area
                continue
            if donor is None or area > row[donor]:
                donor = i
            decay = 1. if anchor["active"] else np.exp(-rate*(time-anchor["time_s"]))
            elastic += area*decay*(anchor["elastic_m"] @ _axes(before[target],anchor["face"]))
            weight += area
        retained += weight
        if active:
            unseeded += sum(row.values())-weight
            face, shape = s["target_face"],s["target_shape"]
        elif donor is not None:
            face, shape = _dormant_site(prior[donor],original,revised)
        else:
            continue
        axes = _axes(after[target],face)
        local = axes @ elastic/sum(row.values())
        if active:
            law = laws[target]
            limit = law["mu"]*s["pressure_Pa"]/law["kt_Pa_m"]
            length = np.linalg.norm(local)
            if length > limit:
                local *= limit/length
            right[j] = -law["kt_Pa_m"]*local @ axes
        anchors.append([[source,s["face"],s["quadrature"]],
                        dict(active=active,target=target,face=face,shape=shape,
                             time_s=time,elastic_m=local.tolist())])

    def summary(rows, shear):
        report = _resultant(rows,shear)
        report["unmapped_m2"] = sum(s["area_m2"] for s in rows if s["target"] is None)
        report["partners"] = {}
        for target in search[source]:
            mask = np.array([s["target"]==target for s in rows])
            report["partners"][target] = dict(
                _resultant(rows,shear*mask[:,None]),
                pressed_m2=sum(s["area_m2"] for s in rows
                               if s["target"]==target and s["pressure_Pa"]>0))
        return report
    return anchors,dict(before=summary(a,left),after=summary(b,right),
                        carried_reference_m2=retained,discarded_reference_m2=dropped,
                        fresh_pressed_reference_m2=unseeded,shear_Pa=right.tolist())


def remesh(*, geometry, rebuilt, bodies, pairs, restart, controls=None, mixed=False):
    """Return a tracked solve input (add steps) with coverage and traction diagnostics."""
    if type(mixed) is not bool:
        raise ValueError("mixed must be boolean")
    if (restart["model"] != follower_solid._digest(geometry,bodies,pairs,controls,True)
            or geometry["frame"]!=rebuilt["frame"] or bodies.keys()!=rebuilt["bodies"].keys()):
        raise ValueError("check tracked restart model, frame and body names")
    search = follower_contact._search(bodies,pairs,allow_friction=True)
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
    previous, current = [follower_contact._step(s, search, {})[0] for s in (old,new)]
    state = dict(model=follower_solid._digest(rebuilt,output,pairs,controls,True),
                 poses=restart["poses"], time_s=restart["time_s"], temperature_K=t,
                 displacement_m=u, sites=follower_solid._sites(dict(contact=current)))
    state["partners"] = [r[:5] for r in state["sites"]]
    traction = {}
    if any("friction" in pair for pair in pairs):
        if "anchors" not in restart or "cumulative_slip_J" not in restart:
            raise ValueError("missing friction history")
        memory = {tuple(k):v for k,v in restart["anchors"]}
        if len(memory) != len(restart["anchors"]):
            raise ValueError("duplicate friction anchors")
        carry = _mixed if mixed else _carry
        state.update(cumulative_slip_J=restart["cumulative_slip_J"], anchors=[])
        for source, options in search.items():
            if any("friction" in law for law in options.values()):
                anchors, traction[source] = carry(source, previous, current, memory,
                    original, revised, old, new, search, state["time_s"])
                state["anchors"].extend(anchors)
        if memory:
            raise ValueError("unmapped anchor history")
    job = dict(geometry=rebuilt,bodies=output,pairs=pairs,restart=state,
               track_motion=True,controls=controls)
    result = dict(job=job, transfer=reports, traction=traction)
    if mixed:
        result["ledger"] = dict(cumulative_slip_J=state.get("cumulative_slip_J",0.),
                                transfer_slip_J=0., friction_J=dict.fromkeys(bodies,0.))
    return result


def solve(*, geometry, rebuilt, bodies, pairs, before, after, controls=None, mixed=False):
    """Advance to a mesh change, project committed fields, then resume on the new mesh."""
    base = dict(geometry=geometry,bodies=bodies,pairs=pairs,controls=controls)
    start = follower_solid.solve(**base,steps=before,track_motion=True)
    mapping = remesh(**base,mixed=mixed,rebuilt=rebuilt,restart=start["restart"])
    end = follower_solid.solve(**mapping["job"],steps=after)
    return dict(before=start,mapping=mapping,after=end)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=argparse.FileType("r", encoding="utf-8"))
    print(json.dumps(remesh(**json.load(parser.parse_args().job)), allow_nan=False))
