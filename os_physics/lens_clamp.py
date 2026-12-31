"""Clamped circular optics with a polygonal rim and two spherical caps."""
import numpy as np
from . import annulus, solid, transfer
from ._radiation import _SHAPE, _WEIGHTS


def geometry(frame, radius_m, thickness_m, shape, curvature_per_m, clear_radius_m, seat_bands, *, with_rim=False):
    """Collapse the inner cylinder to one vertex per axial plane."""
    nr, nt, nz = shape
    c = np.asarray(curvature_per_m, float)
    if (c.shape != (2,) or not np.isfinite(c).all() or not 0 < radius_m < np.inf
            or np.any(abs(c)*radius_m >= 1)):
        raise ValueError("give two signed curvatures with |curvature| times radius below one")
    ring = annulus.solve(shape, radius_m, 2*radius_m, thickness_m, frame)
    layers = np.arange((nr+1)*nt*(nz+1)).reshape(nz+1,nt,nr+1)
    layers[:,:,0] = layers[:,0:1,0]
    kept, mapping = np.unique(layers.ravel(), return_inverse=True)
    ids = mapping.reshape(layers.shape)
    if (type(seat_bands) is not int or not 1 <= seat_bands < nr
            or not 0 < clear_radius_m < radius_m):
        raise ValueError("clear aperture and seat must each span at least one radial band")
    r = np.r_[np.linspace(0, clear_radius_m, nr-seat_bands+1)[:-1],
              np.linspace(clear_radius_m, radius_m, seat_bands+1)]
    angle = np.arange(nt)*2*np.pi/nt
    sag = c[:,None]*r**2/(1+np.sqrt(1-(c[:,None]*r)**2))
    sag[1] += thickness_m
    if min(sag[1]-sag[0]) <= 0:
        raise ValueError("lens surfaces intersect before the rim")
    z = np.linspace(*sag, nz+1)
    x = np.stack(np.broadcast_arrays(r*np.cos(angle[:,None]), r*np.sin(angle[:,None]),
                                     z[:,None,:]), axis=-1).reshape(-1,3)[kept]

    def collapse(indices):
        table = mapping[indices]
        return table[np.all(np.diff(np.sort(table, axis=1), axis=1) > 0, axis=1)]

    cells = collapse(ring["tetrahedra"])
    volumes = np.linalg.det(x[cells[:,1:]]-x[cells[:,:1]])/6
    if not np.isfinite(volumes).all() or np.any(volumes <= 0):
        raise ValueError("nonpositive lens volume, check geometry and mesh")
    patches = {}
    for name, side, layer in (("back","z-",0), ("front","z+",-1)):
        faces = collapse(ring["faces"][side])
        boundary = ids[layer,:,nr-seat_bands:].ravel()
        outer = np.isin(faces, boundary).all(axis=1)
        # Associate all outer triangles with its starting sector.
        sectors = []
        for i in range(nt):
            quad = ids[layer,[i,(i+1)%nt],nr-seat_bands:].ravel()
            sectors.append(faces[np.isin(faces, quad).all(axis=1)])
        patches[name] = dict(clear=faces[~outer], pads=np.asarray(sectors))
    mesh = x, cells, patches, float(volumes.sum())
    if with_rim:
        return (*mesh, collapse(ring["faces"]["outer"]))
    return mesh


def figure(x, faces, motion):
    """Fit one area-weighted rigid motion over the clear aperture."""
    pts = x[faces]
    normals = np.cross(pts[:,1]-pts[:,0], pts[:,2]-pts[:,0])
    areas = np.linalg.norm(normals, axis=1)/2
    normals /= 2*areas[:,None]
    weights = (areas[:,None]*_WEIGHTS).ravel()/areas.sum()
    samples = (_SHAPE @ pts).reshape(-1,3)
    d = np.asarray(motion["displacement_m"])
    u = (_SHAPE @ d[faces]).reshape(-1,3)
    if "mid_edges" in motion:
        u += transfer._edge_correction(faces, np.repeat(faces,len(_SHAPE),axis=0),
            np.tile(_SHAPE,(len(faces),1)), d, motion["mid_edges"], motion["mid_displacement_m"])
    center = weights @ samples
    shift = weights @ u
    a = samples-center
    b = a+(u-shift)
    rotation = transfer._rotation((weights[:,None]*b).T @ a)
    translation = shift+(np.eye(3)-rotation) @ center
    residual = b @ rotation-a
    sag = np.sum(residual*np.repeat(normals,len(_SHAPE),axis=0), axis=1)
    return dict(area_m2=float(areas.sum()), triangles=faces.tolist(),
                pose=transfer._transform(rotation, translation),
                sag_rms_m=float(np.sqrt(weights @ sag**2)), sampled_pv_m=float(np.ptp(sag)),
                samples_m=samples.tolist(), weights=weights.tolist(),
                residual_m=residual.tolist(), sag_m=sag.tolist())


def solve(frame, source, radius_m, thickness_m, shape, curvature_per_m, material,
          pad_forces_N, seat, clear_radius_m, seat_bands=1, gravity_m_s2=(0,0,0), order=1, delta_K=None,
          stress_optic=None, thermal=None, pad_stops=(), refraction=None, remesh_from=None):
    """Apply axial forces on the outer front band over a bonded or unilateral rear seat."""
    nr, nt, nz = shape
    if type(nr) is not int or nr < 2 or type(nt) is not int or nt < 4:
        raise ValueError("use at least two radial bands and four angular sectors")
    x, cells, patches, volume, rim = geometry(
        frame, radius_m, thickness_m, shape, curvature_per_m, clear_radius_m, seat_bands, with_rim=True)
    forces = np.asarray(pad_forces_N, float)
    if forces.ndim == 0:
        forces = np.full(nt, float(forces))
    if forces.shape != (nt,) or not np.isfinite(forces).all() or min(forces) < 0:
        raise ValueError("provide nonnegative clamp force per sector")
    separate = "contact" in seat
    if remesh_from is not None and (
            not separate or order != 2 or not isinstance(remesh_from, dict)
            or not {"case", "contact"} <= remesh_from.keys()):
        raise ValueError("remesh_from requires a previous lens contact result and a heated P2 seat")
    if separate:
        if order not in (1,2) or thermal is None or delta_K is not None or pad_stops:
            raise ValueError("rear contact needs a heated lens without front stops or delta_K")
        if set(seat)-{"barrel", "sleeve", "flange"} != {"guide", "contact", "moves_m", "friction_fraction"}:
            raise ValueError("give guide, contact, moves_m and friction_fraction")
    elif set(seat) != {"normal_N_m3","tangent_N_m3"} or min(seat.values()) <= 0:
        raise ValueError("bonded seat needs positive normal and tangent stiffness")
    tractions = []
    for faces, force in zip(patches["front"]["pads"], forces):
        a, b, c = x[faces].transpose(1,0,2)
        area = np.linalg.norm(np.cross(b-a,c-a),axis=1).sum()/2
        tractions.extend([[face,[0.,0.,-float(force/area)]] for face in faces.tolist()])
    case = dict(frame=frame, nodes_m=x.tolist(), tetrahedra=cells.tolist(),
                material_ids=[0]*len(cells), materials=[material], fixed=[], order=order,
                tractions=tractions, gravity_m_s2=gravity_m_s2)
    if not separate:
        case["foundations"] = [dict(faces=patches["back"]["pads"].reshape(-1,3).tolist(), **seat)]
    if pad_stops:
        stops = []
        for spec in pad_stops:
            sector = spec["sector"]
            if (set(spec)-{"subdivisions"} != {"sector", "stiffness_N_m3", "gap_m"}
                    or type(sector) is not int or not 0 <= sector < nt):
                raise ValueError("front stops need sector, stiffness_N_m3 and gap_m")
            stops.append(dict(faces=patches["front"]["pads"][sector].tolist(), normal=[0,0,1],
                              **{k:v for k,v in spec.items() if k != "sector"}))
        case["stops"] = stops
    if separate:
        from ._lens_heat import supported
        resolved, contact, ledger = supported(case, patches, thermal, rim, remesh_from=remesh_from, **seat)
        last = contact["history"][-1]
        motion = last["structure"]
        temperature = last["temperature_K"][:len(x)]
        heat = dict(temperature_K=temperature, reference_K=thermal["reference_K"],
                    peak_K=max(temperature), minimum_K=min(temperature))
        if order == 2:
            # Barrel and sleeve vertices follow the glass vertices.
            # Global edge ordering can interleave different bodies in general.
            glass_edges = [i for i,e in enumerate(contact["mid_edges"]) if max(e)<len(x)]
            case["thermal_edges"] = [contact["mid_edges"][i] for i in glass_edges]
            def mid(row):
                return [row["mid_temperature_K"][i] for i in glass_edges]
            heat.update(mid_edges=case["thermal_edges"], mid_temperature_K=mid(last))
            case["mid_delta_K"] = np.asarray(mid(last))-heat["reference_K"]
            temperatures = temperature+mid(last)
            heat.update(peak_K=max(temperatures), minimum_K=min(temperatures))
        case["delta_K"] = (np.asarray(heat["temperature_K"])-heat["reference_K"]).tolist()
    elif thermal is None:
        case["delta_K"] = np.broadcast_to(0. if delta_K is None else delta_K, (len(x),)).tolist()
        motion = solid.solve(**case)
    else:
        from ._lens_heat import evaluate
        if delta_K is not None:
            raise ValueError("thermal derives delta_K from solved temperatures")
        motion, heat = evaluate(case, patches, **thermal)
        case["delta_K"] = (np.asarray(heat["temperature_K"])-heat["reference_K"]).tolist()
    result = dict(source=source, frame=frame, volume_m3=volume, case=dict(kind="solid",**case),
                fields=motion, clear_radius_m=clear_radius_m,
                surfaces={key: figure(x, row["clear"], motion) for key,row in patches.items()})
    if thermal is not None and "moments" in heat:
        result["case"].pop("delta_K")
        result["case"].update(heat["moments"])
        case.update(thermal_edges=heat["mid_edges"],
                    mid_delta_K=np.asarray(heat["mid_temperature_K"])-heat["reference_K"])
    if separate:
        result.update(case=resolved, contact=contact)
    if thermal is not None:
        result["thermal"] = heat

    def optics(output, model, fields):
        if stress_optic is not None:
            from ._lens_optic import evaluate
            output["stress_optic"] = evaluate(model, fields, output["surfaces"], **stress_optic)
        if refraction is not None:
            from ._lens_trace import evaluate
            # The barrel shares contact coordinates, but is a distinct material.
            optical = dict(fields, displacement_m=fields["displacement_m"][:len(x)])
            if separate and len(resolved["structure"]["materials"]) > 1:
                if order == 2:
                    optical.update(mid_edges=model["thermal_edges"],
                                   mid_displacement_m=[fields["mid_displacement_m"][i] for i in glass_edges])
                combined = resolved["structure"]
                names = ["barrel"] if seat.get("barrel") is not None else []
                if (seat.get("sleeve") or {}).get("shell") is not None:
                    names.append("sleeve")
                blocks = {name: [] for name in names}
                for cell, mat in zip(combined["tetrahedra"][len(cells):], combined["material_ids"][len(cells):]):
                    blocks[names[mat-1]].append(cell)
                model = dict(model, blocks=blocks, assembly_nodes_m=combined["nodes_m"])
                optical["assembly_deformed_m"] = fields["deformed_m"]
            output["refraction"] = evaluate(model, optical, output["surfaces"], **refraction)

    optics(result, case, motion)
    if separate:
        snapshots = []
        for row in contact["history"][:-1]:
            fields = row["structure"]
            report = dict(time_s=row["time_s"], surfaces={
                key: figure(x, side["clear"], fields) for key, side in patches.items()})
            delta = np.asarray(row["temperature_K"][:len(x)])-thermal["reference_K"]
            model = dict(case, delta_K=delta.tolist())
            if order == 2:
                model["mid_delta_K"] = np.asarray(mid(row))-thermal["reference_K"]
            optics(report, model, fields)
            snapshots.append(report)
        snapshots.append(dict(time_s=last["time_s"], **{
            key: result[key] for key in ("surfaces","stress_optic","refraction") if key in result}))
        if ledger is not None:
            result["remesh"] = ledger
            for snapshot in snapshots:
                snapshot["elapsed_s"] = ledger["offset_s"]+snapshot["time_s"]
        result["optical_history"] = snapshots
    return result
