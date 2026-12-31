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


def remesh(*, geometry, rebuilt, bodies, pairs, restart, controls=None):
    """Return a tracked solve input (add steps) with coverage and traction diagnostics."""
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
        state.update(cumulative_slip_J=restart["cumulative_slip_J"], anchors=[])
        for source, options in search.items():
            if any("friction" in law for law in options.values()):
                anchors, traction[source] = _carry(source, previous, current, memory,
                    original, revised, old, new, search, state["time_s"])
                state["anchors"].extend(anchors)
        if memory:
            raise ValueError("unmapped anchor history")
    job = dict(geometry=rebuilt,bodies=output,pairs=pairs,restart=state,
               track_motion=True,controls=controls)
    return dict(job=job, transfer=reports, traction=traction)


def solve(*, geometry, rebuilt, bodies, pairs, before, after, controls=None):
    """Advance to a mesh change, project committed fields, then resume on the new mesh."""
    base = dict(geometry=geometry,bodies=bodies,pairs=pairs,controls=controls)
    start = follower_solid.solve(**base,steps=before,track_motion=True)
    mapping = remesh(**base,rebuilt=rebuilt,restart=start["restart"])
    end = follower_solid.solve(**mapping["job"],steps=after)
    return dict(before=start,mapping=mapping,after=end)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=argparse.FileType("r", encoding="utf-8"))
    print(json.dumps(remesh(**json.load(parser.parse_args().job)), allow_nan=False))
