"""Legacy ASCII VTK export of solid and assembly tetrahedra."""

import argparse
from io import StringIO
import json
from pathlib import Path

import numpy as np

from . import solve
from .project import loads


def _array(values, shape, name):
    a = np.asarray(values, dtype=float)
    if a.shape != shape or not np.isfinite(a).all():
        raise ValueError(f"{name} needs finite data with shape {shape}")
    return a


def render_faces(observations, index, *, source, magnification=1.):
    """Export P1 observation faces in OS Render millimetres with physical fields alongside."""
    if (not observations or type(index) is not int or not isinstance(source,str)
            or not source.strip() or not 0 <= magnification < np.inf):
        raise ValueError("give observation faces, sample index, source and display scale")
    objects, fields = [], {}
    for name, face in observations.items():
        row = face["history"][index]
        stamp = (face["frame"], row.get("time_s"))
        if objects and stamp != common:
            raise ValueError("align observation frames and times")
        common = stamp
        n = len(face["points_m"])
        xyz = _array(face["points_m"],(n,3),"points_m")
        u = _array(row["displacement_m"],(n,3),"displacement_m")
        tri = np.asarray(face["triangles"])
        if (tri.ndim!=2 or tri.shape[1]!=3 or tri.dtype.kind not in "iu" or not len(tri)
                or tri.min()<0 or tri.max()>=n):
            raise ValueError("provide face triangles")
        objects.append(dict(id=name,vertices=((xyz+magnification*u)*1000).tolist(),
                            triangles=tri.tolist()))
        fields[name] = dict(points_m=xyz.tolist(),displacement_m=u.tolist())
        if "temperature_K" in row:
            fields[name]["temperature_K"] = _array(row["temperature_K"],(n,),"temperature_K").tolist()
    return dict(scene=dict(objects=objects), fields=fields, source=source,
                frame=common[0], time_s=common[1], magnification=magnification)


def render_registered(packet, pick, observation, index, *, source, magnification=1.,
                      expected=None, tolerance_m=1e-9):
    """Verify a native Mech observation and transport its identity to a Render query."""
    from .instrument import register, _digest
    from ._instrument import sample
    if not isinstance(source,str) or not source.strip() or not 0<=magnification<np.inf:
        raise ValueError("give source and finite nonnegative display scale")
    data = dict(packet)
    claimed = data.pop("observation_id")
    if claimed!="sha256:"+_digest(data):
        raise ValueError("changed Mech observation content")
    audit = register(packet,pick,observation,tolerance_m)
    item = next(part for part in packet["instances"] if part["id"]==pick["instance"])
    identity = dict(observation_id=claimed,assembly_id=data["assembly_id"],pose_id=data["pose_id"],
                    design_id=item["design_id"],instance=item["id"],instance_path=item["instance_path"],
                    face=pick["face"])
    if expected is not None and expected!=identity:
        raise ValueError("re-register the changed Mech selection")
    tri = item["triangles"][pick["triangle"]]
    w = _array(pick["weights"],(3,),"weights")
    if (min(w)<0 or abs(sum(w)-1)>1e-10 or not np.allclose(
            w @ np.asarray(item["vertices_mm"])[tri],_array(pick["mesh_point_mm"],(3,),"mesh_point_mm"),
            rtol=1e-12,atol=1e-9)):
        raise ValueError("pick point does not match its triangle")
    result = sample(observation["frame"],packet,item["id"],pick["face"],observation,index,tolerance_m)
    obj = result["render"]["objects"][0]
    ids = result["vertex_indices"]
    points = np.asarray(item["vertices_mm"])[ids]/1000
    state = dict(points_m=points.tolist(),displacement_m=result["mapping"]["displacement_m"],
                 residual_m=result["optics"]["residual_m"],
                 cad_triangles=np.flatnonzero(np.asarray(item["triangle_faces"])==pick["face"]).tolist())
    if "temperature_K" in result["mapping"]:
        state["temperature_K"] = result["mapping"]["temperature_K"]
    obj.update(id="registered-"+_digest(identity),vertices=(1000*(points+magnification*np.asarray(state["displacement_m"]))).tolist(),
               triangle_faces=[pick["face"]]*len(obj["triangles"]),
               **{k:identity[k] for k in ("instance","instance_path","design_id")})
    return dict(scene=result["render"],identity=identity,registration=audit,fields={obj["id"]:state},
                source=source,frame=observation["frame"],time_s=result["time_s"],
                magnification=magnification)


def render_quadratic(nodes_m, faces, *, frame, source, solid=None, heat=None,
                     magnification=1., time_s=None):
    """Tessellate each P2 face into four chords and retain its polynomial fields."""
    if solid is None and heat is None:
        raise ValueError("provide solid or heat results")
    n = len(nodes_m)
    x = _array(nodes_m,(n,3),"nodes_m")
    tri = np.asarray(faces)
    if (tri.ndim != 2 or tri.shape[1] != 3 or not len(tri) or tri.dtype.kind not in "iu"
            or tri.min()<0 or tri.max()>=n or any(len(set(t))!=3 for t in tri)):
        raise ValueError("give vertex triples")
    xyz = [*x]
    parents, children, edge_ids = [], [], {}
    for a,b,c in tri:
        mids = []
        for pair in ((a,b),(b,c),(c,a)):
            key = tuple(sorted(pair))
            if key not in edge_ids:
                edge_ids[key] = len(xyz)
                xyz.append(x[list(key)].mean(axis=0))
            mids.append(edge_ids[key])
        i,j,k = mids
        parents.append([a,b,c,i,j,k])
        children.extend([[a,i,k],[i,b,j],[k,j,c],[i,j,k]])

    def field(result, name, shape):
        edges = np.asarray(result["mid_edges"])
        if (edges.ndim!=2 or edges.shape[1]!=2 or edges.dtype.kind not in "iu"
                or edges.min()<0 or edges.max()>=n):
            raise ValueError("invalid mid_edges")
        lookup = {tuple(sorted(e)):i for i,e in enumerate(edges)}
        if len(lookup)!=len(edges) or edge_ids.keys()-lookup.keys():
            raise ValueError("missing or duplicate mid_edges")
        vertex = _array(result[name],(n,)+shape,name)
        middle = _array(result["mid_"+name],(len(edges),)+shape,name)
        return np.concatenate((vertex,middle[[lookup[e] for e in edge_ids]]))

    row = dict(time_s=time_s, displacement_m=np.zeros_like(xyz) if solid is None else
               field(solid,"displacement_m",(3,)))
    if heat is not None:
        row["temperature_K"] = field(heat,"temperature_K",())
    face = dict(frame=frame, points_m=xyz, triangles=children, history=[row])
    packet = render_faces(dict(surface=face),0,source=source,magnification=magnification)
    packet["fields"]["surface"]["parents"] = np.asarray(parents).tolist()
    return packet


def render_assembly(packet, selections, *, source, magnification=1., tolerance_m=1e-9):
    """Combine concurrent registered observations into a single native scene."""
    result = None
    for spec in selections:
        entry = render_registered(packet,source=source,magnification=magnification,
                                  tolerance_m=tolerance_m,**spec)
        if result is None:
            result = dict(entry,identities={},registration={},fields={},
                          scene=dict(entry["scene"],objects=[]))
            del result["identity"]
        if (result["frame"],result["time_s"])!=(entry["frame"],entry["time_s"]):
            raise ValueError("match assembly times and frames")
        obj, = entry["scene"]["objects"]
        key = obj["id"]
        if key in result["fields"]:
            raise ValueError("duplicate assembly face")
        result["scene"]["objects"].append(obj)
        result["fields"].update(entry["fields"])
        result["identities"][key] = entry["identity"]
        result["registration"][key] = entry["registration"]
    if result is None:
        raise ValueError("select assembly faces")
    return result


def residual_aperture(packet, hits, *, plane, origin_m, u, v, tolerance_m=1e-10, projected=False):
    """Apply residual reflection phase on a flat or projected reference grid."""
    axes = _array([u,v],(2,3),"aperture axes")
    if not np.allclose(axes@axes.T,np.eye(2),rtol=0,atol=1e-12):
        raise ValueError("use orthonormal axes in the undeformed frame")
    normal = np.cross(*axes)
    pitch = _array([plane["dx_nm"],plane["dy_nm"]],(2,),"pitch")*1e-9
    wavelength = plane["wavelength_nm"]*1e-9
    if plane.get("n",1)!=1 or np.any(pitch<=0) or not 0<wavelength<np.inf or not 0<=tolerance_m<np.inf:
        raise ValueError("check vacuum wavelength, grid pitch and tolerance")
    rows,cols = np.shape(plane["ex"])[:2]
    if np.shape(hits)!=(rows,cols) or not rows or not cols:
        raise ValueError("one native hit per aperture sample")
    samples = [render_hit(packet,h) for line in hits for h in line]
    if len({s["id"] for s in samples})!=1:
        raise ValueError("keep one registered face per aperture")
    name = samples[0]["id"]
    obj = next(o for o in packet["scene"]["objects"] if o["id"]==name)
    xyz = np.asarray(packet["fields"][name]["points_m"])
    normals = {}
    for i in {h["triangle"] for line in hits for h in line}:
        a,b,c = xyz[obj["triangles"][i]]
        axis = np.cross(b-a,c-a)
        normals[i] = axis/np.linalg.norm(axis)
        if projected and not normals[i]@normal>0:
            raise ValueError("require front-facing facets")
        if not projected and not np.allclose(normals[i],normal,rtol=0,atol=1e-10):
            raise ValueError("align aperture normal with outward reference facets")
    ij = np.indices((rows,cols))[::-1].reshape(2,-1).T
    expected = _array(origin_m,(3,),"origin")+ij*pitch@axes
    offset = expected-[s["reference_m"] for s in samples]
    error = np.linalg.norm(offset@axes.T if projected else offset,axis=1)
    if error.max()>tolerance_m:
        raise ValueError("aperture grid and reference material points differ")
    residual = np.asarray([s["residual_m"] for s in samples])
    extra = {}
    if projected:
        local = np.array([normals[h["triangle"]] for line in hits for h in line])
        cosine = local@normal
        height = (np.sum(residual*local,axis=1)*cosine).reshape(rows,cols)
        extra.update(cos_incidence=cosine.reshape(rows,cols).tolist(),
                     reference_sag_m=(-offset@normal).reshape(rows,cols).tolist(),
                     triangle_count=len(normals))
    else:
        height = (residual@normal).reshape(rows,cols)
    if "temperature_K" in samples[0]:
        extra["temperature_K"] = np.array([s["temperature_K"] for s in samples]).reshape(rows,cols).tolist()
    # Positive height toward the source shortens the vacuum round trip.
    phase = -4*np.pi*height/wavelength
    output = dict(plane)
    for k in ("ex","ey"):
        parts = _array(plane[k],(rows,cols,2),k)
        field = (parts[...,0]+1j*parts[...,1])*np.exp(1j*phase)
        output[k] = np.stack((field.real,field.imag),axis=-1).tolist()
    return dict(plane=output,identity=samples[0]["identity"],frame=packet["frame"],
                source=packet["source"],time_s=packet["time_s"],height_m=height.tolist(),
                phase_rad=phase.tolist(),max_grid_error_m=float(error.max()),**extra)


def render_hit(packet, hit):
    """Sample the original physical fields at a native OS Render query hit."""
    name = hit["id"]
    item = next((o for o in packet["scene"]["objects"] if o["id"]==name),None)
    i = hit["triangle"]
    if item is None or type(i) is not int or not 0 <= i < len(item["triangles"]):
        raise ValueError("unknown observation triangle")
    ids = item["triangles"][i]
    w = _array(hit["weights"],(3,),"weights")
    displayed = w @ np.asarray(item["vertices"])[ids]
    if (w.min() < -1e-9 or abs(w.sum()-1)>1e-9 or not np.allclose(displayed,
            _array(hit["mesh_point_mm"],(3,),"mesh_point_mm"),rtol=1e-10,atol=1e-9)):
        raise ValueError("hit does not match displayed triangle")
    state = packet["fields"][name]
    if "parents" in state:
        # Lift chord weights into the reference triangle before evaluating P2.
        parent = state["parents"][i//4]
        basis = np.eye(3)
        local = np.vstack((basis,(basis+np.roll(basis,-1,axis=0))/2))
        a,b,c = w @ local[[parent.index(v) for v in ids]]
        w = np.array([a*(2*a-1),b*(2*b-1),c*(2*c-1),4*a*b,4*b*c,4*c*a])
        ids = parent
    u = w @ np.asarray(state["displacement_m"])[ids]
    point = w @ np.asarray(state["points_m"])[ids]
    result = dict(id=name, frame=packet["frame"], source=packet["source"], time_s=packet["time_s"],
                  reference_m=point.tolist(), displacement_m=u.tolist(), deformed_m=(point+u).tolist())
    if "identity" in packet or "identities" in packet:
        identity = packet["identity"] if "identity" in packet else packet["identities"][name]
        if any(key not in hit or hit[key]!=identity[key]
               for key in ("instance","instance_path","design_id","face")):
            raise ValueError("Render hit does not match the registered CAD face")
        result.update(identity=identity,cad_triangle=state["cad_triangles"][i],
                      residual_m=(w @ np.asarray(state["residual_m"])[ids]).tolist())
    if "temperature_K" in state:
        result["temperature_K"] = float(w @ np.asarray(state["temperature_K"])[ids])
    return result


def _quadratic_cells(cells, n, edges):
    # vtkQuadraticTetra local edge order differs from solver enumeration.
    order = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))
    if edges.ndim != 2 or edges.shape[1] != 2 or edges.dtype.kind not in "iu":
        raise ValueError("mid_edges must contain corner index pairs")
    ids = {tuple(sorted(pair)): n+i for i, pair in enumerate(edges)}
    local = [[tuple(sorted((cell[i], cell[j]))) for i, j in order] for cell in cells]
    if len(ids) != len(edges) or ids.keys() != {pair for row in local for pair in row}:
        raise ValueError("mid_edges must cover each mesh edge exactly once")
    return np.column_stack((cells, [[ids[pair] for pair in row] for row in local]))


def write_vtk(path, case, result=None, *, display_scale=0.0, snapshot_index=None):
    """Write a new VTK file, solving case if no corresponding result is supplied."""
    kind = case.get("kind")
    if kind not in ("solid", "assembly", "parts", "surface_contact"):
        raise ValueError("export requires a solid, assembly, surface_contact or parts case")
    if not np.isfinite(display_scale) or display_scale < 0:
        raise ValueError("display_scale must be finite and nonnegative")
    if snapshot_index is not None and (type(snapshot_index) is not int or snapshot_index<0):
        raise ValueError("snapshot_index requires a nonnegative time index")
    if result is None:
        if snapshot_index is not None:
            if kind=="parts" and case.get("thermal"):
                case = dict(case,thermal=dict(case["thermal"],snapshot_indices=[snapshot_index]))
            elif kind=="assembly":
                case = dict(case,snapshot_indices=[snapshot_index])
        result = solve(case)
    labels = None
    if kind=="parts":
        if result.get("kind")!="parts" or case["frame"]!=result["case"].get("frame",
                result["case"].get("structure",{}).get("frame")):
            raise ValueError("result kind and frame must match parts case")
        labels = result["cell_parts"]
        metadata = dict(case.get("metadata",{}))
        metadata.update(source=case["source"],part_names=list(case["parts"]))
        case = dict(result["case"],metadata=metadata)
        kind,result = case["kind"],result["fields"]
    contact = kind == "surface_contact"
    if contact:
        if len(result["history"]) != len(case["steps"]) or not result["history"]:
            raise ValueError("match contact history to case steps")
        if snapshot_index is None:
            snapshot_index = len(result["history"])-1
        if snapshot_index >= len(result["history"]):
            raise ValueError("choose a zero-based contact step")
        state = result["history"][snapshot_index]
        result = dict(result, structure=state["structure"])
    elif snapshot_index is not None:
        matches = [r for r in result.get("snapshots",[]) if r["index"]==snapshot_index]
        if kind!="assembly" or len(matches)!=1:
            raise ValueError("request a saved thermal snapshot_index")
        state = matches[0]
        result = dict(result,structure=state["structure"],flux_W_m2=state["flux_W_m2"],
                      temperature_K=result["history_K"][snapshot_index])
    mesh = case["structure"] if contact or kind == "assembly" else case
    solid = result["structure"] if contact or kind == "assembly" else result
    if result.get("kind", kind) != kind or solid["frame"] != mesh["frame"]:
        raise ValueError("result kind and frame must match case")
    n = len(mesh["nodes_m"])
    m = len(mesh["tetrahedra"])
    nodes = _array(mesh["nodes_m"], (n, 3), "nodes_m")
    cells = np.asarray(mesh["tetrahedra"])
    if (not m or cells.shape != (m, 4) or cells.dtype.kind not in "iu"
            or cells.min() < 0 or cells.max() >= n):
        raise ValueError("provide valid tetrahedron indices")
    u = _array(solid["displacement_m"], (n, 3), "displacement_m")
    deformed = _array(solid["deformed_m"], (n, 3), "deformed_m")
    if not np.allclose(nodes + u, deformed, rtol=1e-13, atol=0):
        raise ValueError("result geometry does not match case")
    reaction = _array(solid["reaction_N"], (n, 3), "reaction_N")
    order = mesh.get("order", 1)
    if order not in (1, 2) or (order == 2) != ("mid_edges" in solid):
        raise ValueError("result order must match case")
    corners = n
    if order == 2:
        edges = np.asarray(solid["mid_edges"])
        cells = _quadratic_cells(cells, n, edges)
        size = (len(edges), 3)
        nodes = np.vstack((nodes, nodes[edges].mean(axis=1)))
        u = np.vstack((u, _array(solid["mid_displacement_m"], size, "mid_displacement_m")))
        reaction = np.vstack((reaction, _array(solid["mid_reaction_N"], size, "mid_reaction_N")))
        deformed = nodes + u
        n = len(nodes)

    def thermal_field(values, name, integrated=False):
        a = _array(values, (corners,), name)
        if order == 2:
            # Thermal solve remains linear. Integrated watts only act on corners.
            mids = np.zeros(len(edges)) if integrated else a[edges].mean(axis=1)
            a = np.concatenate((a, mids))
        return a

    stress = _array(solid["stress_Pa"], (m, 6), "stress_Pa")
    tensor = stress[:, [0, 3, 5, 3, 1, 4, 5, 4, 2]].reshape(-1, 3)
    geometry = _array(nodes + display_scale * u, (n, 3), "display geometry")
    info = dict(kind=kind, order=order, frame=mesh["frame"], display_scale=float(display_scale),
                metadata=case.get("metadata", {}))
    if contact:
        info["step_index"] = snapshot_index
        if "time_s" in state:
            info["time_s"] = state["time_s"]
        if "ties" in solid:
            info["tie_results"] = solid["ties"]
        bodies = info["metadata"].get("bodies", {})
        if bodies:
            names = sorted(bodies, key=lambda k: bodies[k]["cell_offset"])
            info["body_names"] = names
            offsets = [bodies[name]["cell_offset"] for name in names] + [m]
            if offsets[0] != 0 or any(k <= j for j,k in zip(offsets, offsets[1:])):
                raise ValueError("check body cell offsets")
    if kind == "assembly":
        info.update(source=result["projection"]["source"], reference_K=case["reference_K"])
        if snapshot_index is not None:
            info.update(time_s=state["time_s"],snapshot_index=snapshot_index)
        if "additional_projections" in result:
            info["additional_sources"] = {k:v["source"] for k,v in result["additional_projections"].items()}
            if snapshot_index is None:
                info["source_W"] = result["source_W"]
            elif snapshot_index:
                dt = state["time_s"]-result["times_s"][snapshot_index-1]
                info["source_W"] = {k:v/dt for k,v in result["intervals"][snapshot_index-1]["source_J"].items()}
        if "times_s" in result and snapshot_index!=0:
            index = -1 if snapshot_index is None else snapshot_index-1
            info.update(time_s=result["times_s"][index+1 if index>=0 else -1],
                        power_scale=result["power_scale"][index])
    encoded = json.dumps(info, ensure_ascii=False, allow_nan=False).encode("utf-8")
    stream = StringIO()

    def emit(header, values, fmt="%.17g"):
        stream.write(header + "\n")
        np.savetxt(stream, values, fmt=fmt)

    def scalar(name, values, count):
        emit(f"SCALARS {name} double 1\nLOOKUP_TABLE default", _array(values, (count,), name))

    stream.write("# vtk DataFile Version 3.0\n")
    stream.write(f"OS Physics SI display_scale={display_scale:.17g}\n")
    stream.write("ASCII\nDATASET UNSTRUCTURED_GRID\n")
    emit(f"FIELD FieldData 1\nmetadata_utf8 1 {len(encoded)} unsigned_char",
         np.frombuffer(encoded, dtype=np.uint8), "%d")
    emit(f"POINTS {n} double", geometry)
    width = cells.shape[1]
    emit(f"CELLS {m} {(width+1)*m}", cells, str(width) + " %d"*width)
    emit(f"CELL_TYPES {m}", np.full(m, 24 if order == 2 else 10), "%d")
    stream.write(f"POINT_DATA {n}\n")
    emit("VECTORS reference_m double", nodes)
    emit("VECTORS displacement_m double", u)
    emit("VECTORS deformed_m double", deformed)
    emit("VECTORS reaction_N double", reaction)
    for name in ("cartesian_reaction_N","stop_nodal_N","foundation_nodal_N"):
        if name in solid:
            vectors = solid[name]+solid.get("mid_"+name,[])
            emit(f"VECTORS {name} double", _array(vectors,(n,3),name))
    if contact:
        for key in ("relative_velocity_m_s", "absolute_accel_m_s2"):
            if key in solid:
                emit(f"VECTORS {key} double", _array(solid[key], (n, 3), key))
        if "foundation_loads_N" in solid:
            emit("VECTORS foundation_loads_N double",
                 _array(solid["foundation_loads_N"], (n,3), "foundation_loads_N"))
        for key in ("temperature_K", "sink_W"):
            if key in state:
                scalar(key, state[key], n)
    elif kind == "assembly":
        scalar("temperature_K", thermal_field(result["temperature_K"], "temperature_K"), n)
        power = np.asarray(result["projection"]["nodal_power_W"]) * info.get("power_scale", 1.)
        if snapshot_index is None and "applied_power_W" in result:
            power = result["applied_power_W"]
        elif snapshot_index:
            for extra in result.get("additional_projections",{}).values():
                power += np.asarray(extra["nodal_power_W"])*extra["power_scale"][snapshot_index-1]
        if snapshot_index!=0:
            scalar("nodal_power_W", thermal_field(power, "nodal_power_W", integrated=True), n)
    elif mesh.get("delta_K") is not None:
        scalar("delta_K", thermal_field(mesh["delta_K"], "delta_K"), n)
    stream.write(f"CELL_DATA {m}\n")
    emit("TENSORS stress_Pa double", tensor)
    scalar("material_id", mesh["material_ids"], m)
    if "von_mises_Pa" in solid:
        scalar("von_mises_Pa", solid["von_mises_Pa"], m)
    if contact and bodies:
        scalar("body_id", np.repeat(np.arange(len(names)), np.diff(offsets)), m)
    if labels is not None:
        names = {name:i for i,name in enumerate(info["metadata"]["part_names"])}
        scalar("part_id",[names[label] for label in labels],m)
    if "elastic_energy" in solid:
        scalar("elastic_energy_J",solid["elastic_energy"]["cell_J"],m)
    if kind == "assembly":
        emit("VECTORS flux_W_m2 double", _array(result["flux_W_m2"], (m, 3), "flux_W_m2"))
    with Path(path).open("x", encoding="ascii") as destination:
        destination.write(stream.getvalue())


def write_stop_vtk(path, result, interval):
    """Export one transient local stop cloud or P1 reference surface."""
    fields = result["fields"] if result.get("kind") == "parts" else result
    surface = fields.get("stop_surface")
    samples = surface or fields.get("stop_samples")
    if not samples or type(interval) is not int or not 0 <= interval < len(fields["intervals"]):
        raise ValueError("choose a valid zero-based interval with local stop feedback")
    row = fields["intervals"][interval]["stop_feedback"]
    if row["stop"] != samples["stop"]:
        raise ValueError("inconsistent stop index")
    start, end = fields["times_s"][interval:interval+2]
    n = len(samples["points_m"])
    points = _array(samples["points_m"], (n, 3), "points_m")
    if surface:
        from .contact_heat import operator
        ids = np.asarray(surface["nodes"])
        faces = np.asarray(surface["faces"])
        history = np.asarray(fields["history_K"][interval+1])
        if (ids.shape != (n,) or ids.dtype.kind not in "iu" or len(np.unique(ids)) != n
                or np.any(ids < 0) or np.any(ids >= len(history)) or row["nodes"] != ids.tolist()
                or not 0 <= start < end):
            raise ValueError("inconsistent surface nodes or interval")
        p, trial, heat = [_array(row[key], (n,), key) for key in
                          ("signed_pressure_Pa", "trial_signed_pressure_Pa", "nodal_heat_J")]
        T = _array(history[ids], (n,), "temperature_K")
        P = operator(points, faces, p, 1.)
        B = operator(points, faces, trial, surface["slope_W_m2K_Pa"], surface["background_W_m2K"])
        compression = np.asarray(P.sum(axis=1)).ravel()
        if (not np.allclose((end-start)*(B @ (T-row["bath_K"])), heat, rtol=1e-10, atol=1e-12)
                or not np.allclose([compression.sum(), B.sum(), heat.sum(), np.max(abs(p-trial))],
                                   [row["compression_N"], row["conductance_W_K"], row["heat_J"],
                                    row["max_mismatch_Pa"]], rtol=1e-10, atol=1e-12)):
            raise ValueError("inconsistent clipped heat, load or conductance")
        scalars = dict(node=ids, signed_pressure_Pa=p, trial_signed_pressure_Pa=trial,
                       temperature_K=T, nodal_heat_J=heat, nodal_compression_N=compression)
    else:
        area = _array(samples["area_weights_m2"], (n,), "area_weights_m2")
        names = ("pressure_Pa", "temperature_K", "sample_delta_K",
                 "sample_conductance_W_K", "sample_heat_J")
        pressure, temperature, delta, conductance, heat = [
            _array(row[name], (n,), name) for name in names]
        if (not n or np.any(area <= 0) or np.any(pressure < 0) or np.any(conductance < 0)
                or np.any(temperature <= 0) or not 0 <= start < end):
            raise ValueError("invalid quadrature fields or times")
        expected = (end-start)*conductance*delta
        if (not np.allclose(temperature, row["bath_K"]+delta, rtol=1e-13, atol=1e-12)
                or not np.allclose(heat, expected, rtol=1e-10, atol=1e-12)
                or not np.allclose([area @ pressure, conductance.sum(), heat.sum()],
                                   [row["compression_N"], row["conductance_W_K"], row["heat_J"]],
                                   rtol=1e-10, atol=1e-12)):
            raise ValueError("inconsistent stop heat, load or conductance")
        scalars = dict(area_weights_m2=area)
        scalars.update(zip(names, (pressure, temperature, delta, conductance, heat)))
    info = {key: row[key] for key in ("source", "stop", "bath_K", "max_mismatch_Pa",
                                       "compression_N", "conductance_W_K", "heat_J")}
    info.update(frame=samples["frame"], interval=interval, start_s=start, end_s=end,
                coordinates="reference_m", positive_heat="to bath")
    if result.get("kind") == "parts":
        info["model_source"] = result["source"]
    if surface:
        info.update(clip_P1=True, background_W_m2K=surface["background_W_m2K"],
                    slope_W_m2K_Pa=surface["slope_W_m2K_Pa"])
    encoded = json.dumps(info, ensure_ascii=False, allow_nan=False).encode("utf-8")
    with Path(path).open("x", encoding="ascii") as stream:
        stream.write("# vtk DataFile Version 3.0\nOS Physics SI stop data\n"
                     "ASCII\nDATASET UNSTRUCTURED_GRID\n")
        stream.write(f"FIELD FieldData 1\nmetadata_utf8 1 {len(encoded)} unsigned_char\n")
        np.savetxt(stream, np.frombuffer(encoded, dtype=np.uint8), fmt="%d")
        stream.write(f"POINTS {n} double\n")
        np.savetxt(stream, points, fmt="%.17g")
        if surface:
            count = len(faces)
            stream.write(f"CELLS {count} {4*count}\n")
            np.savetxt(stream, faces, fmt="3 %d %d %d")
            stream.write(f"CELL_TYPES {count}\n" + "5\n"*count)
        else:
            stream.write(f"CELLS {n} {2*n}\n")
            np.savetxt(stream, np.arange(n), fmt="1 %d")
            stream.write(f"CELL_TYPES {n}\n" + "1\n"*n)
        stream.write(f"POINT_DATA {n}\n")
        for name, values in scalars.items():
            stream.write(f"SCALARS {name} double 1\nLOOKUP_TABLE default\n")
            np.savetxt(stream, values, fmt="%.17g")


def write_contact_vtk(path, result, step_index):
    """Export reference contact samples and their integrated and intensive fields."""
    if (result.get("kind") != "surface_contact" or type(step_index) is not int
            or not 0 <= step_index < len(result["history"])):
        raise ValueError("choose a zero-based surface_contact step")
    row = result["history"][step_index]
    n = len(result["weight_m2"])
    xyz = _array(result["sample_m"], (n, 3), "sample_m")
    states = ["open", "stick", "slip"]
    scalars = {k: result[k] for k in ("patch_index", "weight_m2")}
    scalars.update(state_id=[states.index(v) for v in row["state"]])
    for key in ("pressure_Pa", "effective_gap_m", "slip_m", "slip_work_J",
                "heat_out_W", "conductance_W_K"):
        if key in row:
            scalars[key] = row[key]
    info = dict(frame=result["frame"], step_index=step_index, state_names=states,
                coordinates="reference_m", metadata=result.get("metadata", {}))
    if "time_s" in row:
        info["time_s"] = row["time_s"]
    encoded = json.dumps(info, ensure_ascii=False, allow_nan=False).encode("utf-8")
    stream = StringIO()
    stream.write("# vtk DataFile Version 3.0\nOS Physics SI contact samples\n"
                 "ASCII\nDATASET UNSTRUCTURED_GRID\n")
    stream.write(f"FIELD FieldData 1\nmetadata_utf8 1 {len(encoded)} unsigned_char\n")
    np.savetxt(stream, np.frombuffer(encoded, dtype=np.uint8), fmt="%d")
    stream.write(f"POINTS {n} double\n")
    np.savetxt(stream, xyz, fmt="%.17g")
    stream.write(f"CELLS {n} {2*n}\n")
    np.savetxt(stream, np.arange(n), fmt="1 %d")
    stream.write(f"CELL_TYPES {n}\n" + "1\n"*n)
    stream.write(f"POINT_DATA {n}\n")
    for name, values in scalars.items():
        stream.write(f"SCALARS {name} double 1\nLOOKUP_TABLE default\n")
        np.savetxt(stream, _array(values, (n,), name), fmt="%.17g")
    for name, values in (("normal", result["normal"]), ("shear_Pa", row["shear_Pa"]),
                         ("force_N", row["force_N"])):
        stream.write(f"VECTORS {name} double\n")
        np.savetxt(stream, _array(values, (n,3), name), fmt="%.17g")
    with Path(path).open("x", encoding="ascii") as destination:
        destination.write(stream.getvalue())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--display-scale", type=float, default=0.0)
    parser.add_argument("--snapshot-index",type=int)
    parser.add_argument("--contact-cloud", type=int, help="zero-based contact step for sample export")
    parser.add_argument("--stop-interval", type=int, help="zero-based local pressure interval")
    args = parser.parse_args()
    try:
        case = loads(args.case.read_text(encoding="utf-8"))
        if not isinstance(case, dict):
            raise ValueError("expected JSON object")
        if args.contact_cloud is not None:
            if args.stop_interval is not None or args.snapshot_index is not None or args.display_scale != 0:
                raise ValueError("contact clouds use reference positions and contact step index only")
            write_contact_vtk(args.output, solve(case), args.contact_cloud)
            return
        if args.stop_interval is not None:
            if args.snapshot_index is not None or args.display_scale != 0:
                raise ValueError("stop clouds use reference coordinates and interval indices")
            write_stop_vtk(args.output, solve(case), args.stop_interval)
            return
        write_vtk(args.output, case, display_scale=args.display_scale,snapshot_index=args.snapshot_index)
    except (OSError, TypeError, ValueError, KeyError, RuntimeError, ArithmeticError, IndexError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
