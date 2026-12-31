"""Apply an energy wear law to accepted follower steps, cut a skin and re-search."""
import argparse
from copy import deepcopy
import json

import numpy as np

from . import follower_remesh, follower_solid, gmsh
from .overlap import TRIANGLE_RULE


def _law(*, source, slip_J, removed_m3):
    if (not isinstance(source, str) or not source.strip()
            or not 0 < slip_J < np.inf or not 0 <= removed_m3 < np.inf
            or not np.isfinite(removed_m3/slip_J)):
        raise ValueError("give coupon provenance, positive sliding work and nonnegative volume")
    return removed_m3/slip_J


def _replace_nodes(spec, x):
    # Round trip through the original local chart. Keep element tags and winding.
    if "placement" in spec:
        p = spec["placement"]
        x = np.linalg.solve(np.asarray(p["axes"]).T, (x-p["origin_m"]).T).T
    lines = [s.strip() for s in spec["text"].splitlines() if s.strip()]
    start = lines.index("$Nodes")+2
    for i, xyz in enumerate(x/spec["length_m"], start):
        lines[i] = " ".join([lines[i].split()[0], *map(str,xyz)])
    spec["text"] = "\n".join(lines)
    # Preserve any caller-specified patch checks and fail on a stale constraint.
    gmsh.read(**spec)


def _walls(x,cells,ids,vector):
    """Keep every incident non-wearing exterior facet in its own plane."""
    from collections import Counter
    from itertools import combinations

    counts = Counter(face for cell in cells for face in combinations(sorted(cell),3))
    patch = set(map(tuple,np.sort(ids,axis=1)))
    constraints = {i:[] for i in np.unique(ids)}
    for face,count in counts.items():
        if count!=1 or face in patch:
            continue
        a,b,c = x[list(face)]
        n = np.cross(b-a,c-a)
        for i in face:
            if i in constraints:
                constraints[i].append(n/np.linalg.norm(n))
    direction = np.zeros_like(x)
    for i,rows in constraints.items():
        v = vector[i]
        if rows:
            _,s,V = np.linalg.svd(rows)
            basis = V[np.count_nonzero(s>1e-12*s[0]):]
            v = (basis @ v) @ basis
        if np.linalg.norm(v)<=1e-12*np.linalg.norm(vector[i]):
            raise ValueError("wall junction has no admissible retreat direction")
        direction[i] = v/np.linalg.norm(v)
    return direction


def _sweep(x,ids,directions,volume,mass):
    """Integrate the quadratic moving area vector along linear vertex paths."""
    for iteration in range(1,31):
        depth = np.divide(volume,mass,out=np.zeros_like(volume),where=mass>0)
        motion = depth[:,None]*directions
        updated = np.zeros_like(mass)
        for t,w in ((0.,1/6),(.5,4/6),(1.,1/6)):
            a,b,c = (x-t*motion)[ids].transpose(1,0,2)
            projected = (directions[ids]*np.cross(b-a,c-a)[:,None]).sum(axis=2)
            if np.any(projected<=0):
                raise ValueError("inverted or folded wall-constrained skin")
            np.add.at(updated,ids,w*projected/6)
        if np.allclose(updated,mass,rtol=1e-12,atol=0):
            return depth,updated,iteration
        mass = updated
    raise ValueError("unresolved wall-constrained wear volume")


def _cut(spec, groups, samples, normal, pending, impacts=()):
    data = gmsh.read(**spec)
    x = np.array(data["nodes_m"])
    ids = np.array([tri for k in groups for tri in data["faces"][k]])
    a,b,c = x[ids].transpose(1,0,2)
    cross = np.cross(b-a,c-a)
    walls = isinstance(normal,str) and normal == "walls"
    local = walls or isinstance(normal,str) and normal in ("local","clip")
    if local:
        vector = np.zeros_like(x)
        np.add.at(vector,ids,cross[:,None]/6)
        mass = np.linalg.norm(vector,axis=1)
        directions = np.divide(vector,mass[:,None],out=np.zeros_like(x),where=mass[:,None]>0)
        if walls:
            directions = _walls(x,data["tetrahedra"],ids,vector)
            mass = (directions*vector).sum(axis=1)
        if not np.all((directions[ids]*cross[:,None]).sum(axis=2)>0):
            raise ValueError("ambiguous wear direction at a folded skin")
    else:
        normal = (cross[0]/np.linalg.norm(cross[0]) if normal is None else np.asarray(normal,float))
        if normal.shape != (3,) or not abs(np.linalg.norm(normal)-1.) < 1e-10:
            raise ValueError("supply outward unit wear direction")
        area = cross @ normal/2
        if not np.all(area > 0):
            raise ValueError("use a source skin facing the common outward wear direction")
        mass = np.bincount(ids.ravel(), np.repeat(area/3,3), minlength=len(x))
        directions = normal
        normal = normal.tolist()
    volume = np.zeros(len(x)) if pending is None else np.array(pending,float)
    if (volume.shape != mass.shape or not np.isfinite(volume).all()
            or np.any(volume < 0) or np.any(volume[mass==0])):
        raise ValueError("check pending wear by source node")
    carried = float(volume.sum())
    for (face,q,target), row in samples.items():
        volume[ids[face]] += TRIANGLE_RULE[q%3]*row["wear_m3"]
    for row in impacts:
        volume[ids[row["face"]]] += np.array(row["shape"])*row["wear_m3"]
    depth = np.divide(volume,mass,out=np.zeros_like(volume),where=mass>0)
    extra = {}
    if walls:
        depth,mass,steps = _sweep(x,ids,directions,volume,mass)
        extra.update(outward=directions.tolist(),sweep_iterations=steps)
    if isinstance(normal,str) and normal=="clip" and volume.sum()>0:
        from ._follower_clip import retreat
        return dict(pending_in_m3=carried,nodal_m3=volume.tolist(),normal=normal,
                    depth_m=depth.tolist(),nodal_area_m2=mass.tolist(),
                    requested_m3=float(volume.sum()),
                    **retreat(spec,data,groups,depth,float(volume.sum())))
    moved = x-depth[:,None]*directions
    resolved = not np.array_equal(moved,x)
    if resolved:
        _replace_nodes(spec,moved)
    return dict(resolved=resolved, pending_in_m3=carried, nodal_m3=volume.tolist(),
                normal=normal, depth_m=depth.tolist(), nodal_area_m2=mass.tolist(),
                requested_m3=float(volume.sum()), swept_m3=float(mass @ depth),**extra)


def solve(*, geometry, bodies, pairs, batches, materials, coupons, reference_K,
          controls=None, restart=None, volume_rtol=1e-6, directions=None, pending_m3=None, retain_uncut=False):
    """Apply each batch once. Inputs include a directed material-pair coupon table."""
    if not batches or materials.keys() != bodies.keys() or not 0 <= volume_rtol < 1:
        raise ValueError("supply batches, body material IDs and volume_rtol in [0,1)")
    if type(retain_uncut) is not bool:
        raise ValueError("retain_uncut must be boolean")
    laws, reverse = {}, {}
    for pair in pairs:
        a,b = pair["source"],pair["target"]
        if "friction" in pair:
            coupon = dict(coupons[materials[a]][materials[b]])
            if "target_removed_m3" in coupon:
                target_volume = coupon.pop("target_removed_m3")
                reverse[a,b] = _law(**dict(coupon, removed_m3=target_volume))
            value = _law(**coupon)
            if pair["friction"].get("wear_m3_J",value) != value:
                raise ValueError("conflicting wear coefficient")
            laws[a,b] = value, pair["friction"]["heat_to_source"]
    directions = dict(directions or {})
    pending = dict(pending_m3 or {})
    wearing = {a for a,b in laws} | {b for a,b in reverse}
    if (directions.keys() | pending.keys())-wearing or not 0 < reference_K < np.inf:
        raise ValueError("check wear sources and positive temperature datum")
    if not laws:
        raise ValueError("wear requires friction")
    job = dict(geometry=geometry,bodies=bodies,pairs=pairs,restart=restart,
               controls=controls,track_motion=True)
    previous = prior = (restart or {}).get("cumulative_slip_J",0.)
    located = sum(v[0] for k,v in (restart or {}).get("wear",[]))
    history = []
    for steps in batches:
        run = follower_solid.solve(**job,steps=steps)
        samples, impacts = {}, {}
        heat = dict.fromkeys(bodies,0.)
        for step in run["history"]:
            for k,body in step["contact"]["bodies"].items():
                heat[k] += body["friction_J"]
            for s in step["contact"]["samples"]:
                if not s.get("slip_work_J"):
                    continue
                a,b = s["source"],s["target"]
                value,share = laws[a,b]
                key = s["face"],s["quadrature"],b
                row = samples.setdefault(a,{}).setdefault(key,dict(face=key[0],quadrature=key[1],
                    target=b,wear_m3_J=value,slip_J=0.,wear_m3=0.,source_J=0.,target_J=0.))
                w = s["slip_work_J"]
                if (a,b) in reverse:
                    impacts.setdefault(b,[]).append(dict(source=a,face=s["target_face"],
                        shape=s["target_shape"],slip_J=w,wear_m3=reverse[a,b]*w))
                row["slip_J"] += w
                row["wear_m3"] += value*w
                row["source_J"] += share*w
                row["target_J"] += (1-share)*w
        total = run["restart"]["cumulative_slip_J"]
        work = sum(v["slip_J"] for group in samples.values() for v in group.values())
        ledger = dict(slip_J=work, friction_J=heat, heat_error_J=sum(heat.values())-work,
                      history_error_J=total-previous-work, cumulative_slip_J=total)
        previous = total
        rebuilt = deepcopy(job["geometry"])
        cuts, unresolved = {}, {}
        for a in sorted(samples.keys() | pending.keys() | impacts.keys()):
            rows = samples.get(a,{})
            hits = impacts.get(a,[])
            if a not in pending and not any(r["wear_m3"] for r in (*rows.values(),*hits)):
                continue
            cut = _cut(rebuilt["bodies"][a]["mesh"],bodies[a]["skin"],rows,
                       directions.get(a),pending.pop(a,None),hits)
            directions[a] = cut["normal"]
            if cut["resolved"]:
                cuts[a] = cut
            else:
                pending[a] = cut["nodal_m3"]
                unresolved[a] = cut
        batch = dict(run=run, ledger=ledger, cuts=cuts, unresolved=unresolved,
                     sites={a:list(rows.values()) for a,rows in samples.items()})
        if reverse:
            batch["target_sites"] = impacts
        if reverse or retain_uncut:
            ledger.update(chip_J=0., chip_m3=0., chip_error_J=0.)
        history.append(batch)
        if not cuts:
            job = dict(job,restart=run["restart"])
            continue
        # Common-area transfer cannot distinguish skins closer than its
        # geometric tolerance. Never seed new material in that regime.
        renew = sorted(cuts)
        if retain_uncut:
            renew = []
            for a,cut in cuts.items():
                depths = np.array(cut["depth_m"])
                if depths.max() <= 1e-10:
                    renew.append(a)
                elif np.any((depths>0)&(depths<=1e-10)):
                    raise ValueError("cannot distinguish partially cut skin at overlap tolerance")
        edit = dict(bodies=job["bodies"], pairs=pairs, old_material=materials,new_material=materials,
                    reference_K=reference_K, added_K=dict.fromkeys(bodies,reference_K),
                    added_displacement_m={k:[0.]*3 for k in bodies},renew_skin=renew,preserve_unchanged=True)
        mapping = follower_remesh.remesh(geometry=job["geometry"],rebuilt=rebuilt,
            bodies=job["bodies"],pairs=pairs,controls=controls,restart=run["restart"],
            edit=edit,mixed=True)
        for a,cut in cuts.items():
            report = mapping["transfer"][a]
            loss = report["removed_m3"]
            expected = cut["requested_m3"]
            cut.update(removed_m3=loss, added_m3=report["added_m3"], removed_J=report["removed_J"],
                       volume_error_m3=loss-expected)
            if max(abs(loss-expected),report["added_m3"]) > volume_rtol*expected:
                raise ValueError(f"check cut volume and side walls on {a}: {cut}")
        if reverse or retain_uncut:
            ledger["chip_J"] = sum(r["removed_J"] for r in cuts.values())
            ledger["chip_m3"] = sum(r["removed_m3"] for r in cuts.values())
            ledger["chip_error_J"] = sum(r["after_J"]-r["added_J"]-r["before_J"]
                                         for r in mapping["transfer"].values())+ledger["chip_J"]
        batch["mapping"] = mapping
        job = mapping["job"]
    return dict(job=job,history=history,materials=materials,coupons=coupons,
                directions=directions, pending_m3=pending,
                prior_slip_J=prior, located_prior_slip_J=located,
                unlocated_prior_slip_J=prior-located)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=argparse.FileType("r", encoding="utf-8"))
    print(json.dumps(solve(**json.load(parser.parse_args().job)), allow_nan=False))
