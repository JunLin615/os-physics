"""Resolve lens patches on every mesh, then use the assembly heat balance."""
from copy import deepcopy

import numpy as np

from . import assembly


def _patches(patches):
    surfaces = {}
    for name, side in patches.items():
        surfaces[name+"_clear"] = side["clear"]
        surfaces[name+"_band"] = side["pads"].reshape(-1, 3)
        surfaces[name] = np.vstack((side["clear"], surfaces[name+"_band"]))
        for i, faces in enumerate(side["pads"]):
            surfaces[f"{name}_{i}"] = faces

    return surfaces


def evaluate(case, patches, *, sources, baths, order=1, **options):
    x = np.asarray(case["nodes_m"])
    surfaces = _patches(patches)

    def patch(name):
        if name not in surfaces:
            raise ValueError(f"unknown lens thermal patch {name}")
        return surfaces[name]

    loads = {}
    for name, spec in sources.items():
        if (set(spec)-{"power_scale"} != {"patch", "power_W", "source"}
                or not 0 <= spec["power_W"] < np.inf):
            raise ValueError("lens heating needs patch, nonnegative power_W and source")
        faces = patch(spec["patch"])
        a, b, c = x[faces].transpose(1, 0, 2)
        area = np.linalg.norm(np.cross(b-a, c-a), axis=1).sum()/2
        loads[name] = dict(surface_flux=dict(faces=faces.tolist(), source=spec["source"],
                                            inward_W_m2=float(spec["power_W"]/area)))
        if "power_scale" in spec:
            loads[name]["power_scale"] = spec["power_scale"]
    if order == 2:
        from . import quadratic_heat, solid
        if case["order"] != 2 or any("power_scale" in item for item in loads.values()):
            raise ValueError("P2 heat requires P2 solid and constant source power")
        fluxes = []
        for item in loads.values():
            flux = dict(item["surface_flux"])
            name = flux.pop("source")
            if not isinstance(name, str) or not name.strip():
                raise ValueError("provide source provenance")
            fluxes.append(flux)
        fields = quadratic_heat.solve(x, case["tetrahedra"], case["material_ids"],
            fluxes=fluxes, baths=[dict(faces=patch(name), **spec) for name, spec in baths.items()],
            **options)
        temperatures = fields["temperature_K"]+fields["mid_temperature_K"]
        fields.update(bath_patches=list(baths), sources=sources, peak_K=max(temperatures),
                      minimum_K=min(temperatures))
        return solid.solve(**case, **fields["moments"]), fields
    if order != 1:
        raise ValueError("thermal order must be 1 or 2")
    if "initial_K" in options and np.isscalar(options["initial_K"]):
        options["initial_K"] = [options["initial_K"]]*len(x)
    settings = dict(structure=case, absorption=None, triangles=[], fixed_K={},
                    observe=np.unique(surfaces["front_clear"]).tolist(),
                    additional_sources=loads,
                    thermal_baths=[dict(faces=patch(name).tolist(), **spec)
                                   for name, spec in baths.items()], **options)
    fields = assembly.solve(**settings)
    motion = fields.pop("structure")
    fields.update(bath_patches=list(baths), sources=sources, reference_K=settings["reference_K"],
                  peak_K=max(fields["temperature_K"]), minimum_K=min(fields["temperature_K"]))
    return motion, fields


def _intercept(solid, surfaces, previous, *, stage, port, targets, origin_m, frame,
               max_hits, samples=1, geometry="reference"):
    """Resolve a fixed or coupled grid port on opaque facets."""
    from .instrument import solid_stop

    if (frame != solid["frame"] or geometry not in ("reference", "previous", "coupled")
            or not isinstance(targets, dict) or not targets
            or not isinstance(stage.get("source"), str) or not stage["source"].strip()):
        raise ValueError("check solid_stop frame, geometry, targets and grid source")
    motion = {}
    if geometry == "previous":
        if previous is None or any(previous["case"]["structure"][key] != solid[key]
                                   for key in ("nodes_m", "tetrahedra", "material_ids")):
            raise ValueError("previous geometry needs remesh_from on the same mesh")
        old = previous["contact"]["history"][-1]["structure"]
        motion.update(displacement_m=old["displacement_m"], mid_edges=old["mid_edges"],
                      mid_displacement_m=old["mid_displacement_m"])
    faces, absorption, names = [], [], []
    for patch, value in targets.items():
        if patch not in surfaces or type(value) not in (int, float) or not 0 <= value <= 1:
            raise ValueError("give named opaque patches and absorptances in [0,1]")
        ids = surfaces[patch].tolist()
        faces.extend(ids)
        absorption.extend([value]*len(ids))
        names.extend([patch]*len(ids))
    spec = dict(stage=stage, port=port, faces=faces, absorptance=absorption,
                origin_m=origin_m, frame=frame, max_hits=max_hits, samples=samples)
    if geometry == "coupled":
        if solid["order"] != 2:
            raise ValueError("coupled solid_stop requires P2 heat and displacement")
        return dict(spec, patches=names)
    stop = solid_stop(nodes_m=solid["nodes_m"], **spec, **motion)
    stop.update(geometry=geometry, faces=faces, patches=names)
    return stop


def _split_stops(case, counts, from_zero=False):
    """Subdivide between prescribed poses, optionally ramping the first command."""
    steps = case["steps"]
    times = case["thermal"]["times_s"]
    first = 0 if from_zero else 1
    clock, commands = list(times[:first+1]), steps[:first]
    inserted = []
    for i, count in enumerate(counts, first):
        end = steps[i]
        if i == 0:
            start = {key: np.zeros_like(end[key]) for key in ("support_m", "rotation_rad")
                     if key in end}
            if "prescribed_m" in end:
                start["prescribed_m"] = [[k, 0.] for k, _ in end["prescribed_m"]]
        else:
            start = steps[i-1]
        for j in range(1, count):
            f = j/count
            time = times[i] + f*(times[i+1]-times[i])
            if not clock[-1] < time < times[i+1]:
                raise ValueError("stop refinement exceeds time resolution")
            step = deepcopy(end)
            for key in ("support_m", "rotation_rad"):
                if key in end:
                    step[key] = ((1-f)*np.asarray(start[key])+f*np.asarray(end[key])).tolist()
            if "prescribed_m" in end:
                initial = dict(start["prescribed_m"])
                step["prescribed_m"] = [[k, (1-f)*initial[k]+f*v] for k,v in end["prescribed_m"]]
            commands.append(step)
            inserted.append(time)
            clock.append(time)
        clock.append(times[i+1])
        commands.append(end)
    case["steps"] = commands
    case["thermal"]["times_s"] = clock
    return inserted


def _refine_stops(case, solve, levels, sweep, from_zero):
    """Replay on a refined clock so slip and temperature propagate past crossings."""
    if "solid_stops" not in case["steps"][0]:
        raise ValueError("stop refinement needs a coupled solid_stop")
    if levels is not None and (type(levels) is not int or levels < 1):
        raise ValueError("stop_refinements needs a positive integer")
    times = case["thermal"]["times_s"]
    audit = dict(command_times_s=list(times), inserted_s=[])
    if sweep is not None:
        if type(sweep) not in (int, float) or not 0 < sweep < np.inf:
            raise ValueError("stop_sweep_s needs a positive finite spacing")
        intervals = np.diff(np.asarray(times, float))
        if not np.all(np.isfinite(intervals) & (intervals > 0)):
            raise ValueError("stop sweep needs increasing finite times")
        if not from_zero:
            intervals = intervals[1:]
        counts = [int(np.ceil(dt/sweep)) for dt in intervals]
        audit["from_zero"] = from_zero
        audit["sweep_s"] = _split_stops(case, counts, from_zero)

    def signature(row):
        return [[tuple(hit["face"] for hit in path["hits"]) for path in report["paths"]]
                for report in row["solid_stops"].values()]

    for level in range((levels or 0)+1):
        result = solve(case)
        times = case["thermal"]["times_s"]
        paths = list(map(signature, result["history"]))
        changed = [i for i in range(1, len(paths)) if paths[i-1] != paths[i]]
        if not changed or level == (levels or 0):
            audit["remaining_brackets_s"] = [[times[i], times[i+1]] for i in changed]
            # Only the accepted replay deposits energy. Keep optical truncation
            # separate from both escaped light and contact dissipation.
            energy = {}
            for dt, row in zip(np.diff(times), result["history"], strict=True):
                for name, report in row["solid_stops"].items():
                    ledger = energy.setdefault(name, dict(incident_J=0., absorbed_J=0.,
                                                          escaped_J=0., unresolved_J=0.))
                    ledger["absorbed_J"] += float(dt*sum(report["absorbed_W"]))
                    for key in ("incident", "escaped", "unresolved"):
                        ledger[key+"_J"] += float(dt*report[key+"_W"])
            audit["energy"] = energy
            case["metadata"]["stop_refinement"] = audit
            return result
        counts = [1]*(len(paths)-1)
        for i in changed:
            counts[i-1] = 2
        audit["inserted_s"].append(_split_stops(case, counts))


def supported(case, patches, thermal, rim, guide, contact, moves_m, friction_fraction,
              barrel=None, sleeve=None, flange=None, *, remesh_from=None):
    """P1 or P2 lens in a separate elastic guide, moving rear seat and bath."""
    from . import solve

    thermal = dict(thermal)
    if thermal.pop("order", 1) != case["order"]:
        raise ValueError("use a heated P1 lens or set both orders to 2")
    levels = thermal.pop("stop_refinements", None)
    sweep = thermal.pop("stop_sweep_s", None)
    from_zero = thermal.pop("stop_from_zero", False)
    if type(from_zero) is not bool or (from_zero and (sweep is None or remesh_from is not None)):
        raise ValueError("stop_from_zero requires a fresh run with stop_sweep_s")
    if set(thermal) != {"reference_K", "conductivity_W_mK", "sources", "times_s",
                        "initial_K", "capacity_J_m3K"}:
        raise ValueError("provide transient lens properties and sources, with bath on contact only")
    if not isinstance(moves_m, list) or not moves_m or len(moves_m)+1 != len(thermal["times_s"]):
        raise ValueError("one rear seat translation per thermal interval")
    if (set(guide) != {"normal_N_m3", "tangent_N_m3"} or "other" in contact
            or "faces" in contact or "bath_K" not in contact):
        raise ValueError("give front guide stiffnesses and a rear contact with bath_K")
    x = np.asarray(case["nodes_m"])
    surfaces = _patches(patches)
    heat = dict(thermal)
    sources = heat.pop("sources")
    if np.isscalar(heat["initial_K"]):
        heat["initial_K"] = [heat["initial_K"]]*len(x)
    heat.update(fixed_K={}, nodal_power_W=[0.]*len(x))
    params = dict(structure=dict(case), thermal=heat,
                  foundations=[dict(faces=surfaces["front_band"].tolist(), **guide)],
                  patches=[dict(faces=surfaces["back_band"].tolist(), **contact)],
                  steps=[dict(support_m=[move]) for move in moves_m],
                  friction_heat_to_faces=[friction_fraction])
    extension = None
    if flange is not None:
        if (barrel is None or sleeve is None or sleeve.get("shell") is None
                or set(flange) != {"contact", "friction_fraction"}
                or {"other", "faces", "bath_K", "nonmatching", "interior_level"} & set(flange["contact"])):
            raise ValueError("flange needs elastic barrel and sleeve, paired contact and friction_fraction")
        extension = (rim, sleeve["shell"])
    if barrel is not None:
        pair = _extrude(params, 0, extension=extension, **barrel)
    if sleeve is not None:
        _sleeve(params, rim, **sleeve)
    if flange is not None:
        rear, side = pair
        params["patches"].append(dict(faces=rear.tolist(), other=side.tolist(), **flange["contact"]))
        params["friction_heat_to_faces"].append(flange["friction_fraction"])
        for step in params["steps"]:
            step["support_m"].append([0., 0., 0.])
            step["rotation_rad"].append([0., 0., 0.])
    x = np.asarray(params["structure"]["nodes_m"])
    if barrel is not None:
        surfaces["barrel_base"] = np.asarray(heat["baths"][0]["faces"])
        surfaces["barrel_contact"] = np.asarray(params["patches"][0]["other"])
    power = np.zeros(len(x))
    fluxes = []
    stops = {}
    for name, spec in sources.items():
        if set(spec) == {"solid_stop"}:
            report = _intercept(params["structure"], surfaces, remesh_from, **spec["solid_stop"])
            if spec["solid_stop"].get("geometry") == "coupled":
                for step in params["steps"]:
                    step.setdefault("solid_stops", {})[name] = deepcopy(report)
                continue
            stops[name] = report
            for flux in report["fluxes"]:
                fluxes.append(flux)
                ids = flux["faces"][0]
                a, b, c = x[ids]
                watts = np.linalg.norm(np.cross(b-a,c-a))/2*flux["inward_W_m2"]
                power[ids] += watts/3
            continue
        if (set(spec) != {"patch", "power_W", "source"} or spec["patch"] not in surfaces
                or not 0 <= spec["power_W"] < np.inf or not isinstance(spec["source"], str)
                or not spec["source"].strip()):
            raise ValueError("give known patch, nonnegative power_W and source")
        ids = surfaces[spec["patch"]]
        a, b, c = x[ids].transpose(1, 0, 2)
        area = np.linalg.norm(np.cross(b-a,c-a),axis=1)/2
        fluxes.append(dict(faces=ids.tolist(), inward_W_m2=float(spec["power_W"]/area.sum())))
        np.add.at(power, ids.ravel(), np.repeat(area*spec["power_W"]/(3*area.sum()), 3))
    heat["nodal_power_W"] = power.tolist()
    if barrel is not None and barrel.get("radial_bands") and np.ptp(x[surfaces["back_band"],2]):
        # Each band has its own facet normal within each sector. Keep
        # the shared ring edges but project contact history per plane.
        rear = params["patches"][0]
        nt = len(patches["back"]["pads"])
        splits = barrel["sector_splits"]
        if type(splits) is int:
            splits = [splits]*nt
        pads = patches["back"]["pads"]
        bands = pads.shape[1]//2
        sectors = np.repeat(np.arange(nt), splits)
        bands_on_barrel = np.repeat(np.arange(bands), barrel["radial_bands"])
        facets = np.tile((bands_on_barrel[:, None]*nt+sectors).ravel(), 2)
        # Order glass triangles by radial centroid, independent of winding.
        radius = np.linalg.norm(x[pads, :2], axis=-1).mean(axis=2)
        ordered = pads[np.arange(nt)[:, None], np.argsort(radius, axis=1)]
        glass_facets = ordered.reshape(nt, bands, 2, 3).transpose(1, 0, 2, 3)
        for i, glass in enumerate(glass_facets.reshape(-1, 2, 3)):
            partner = surfaces["barrel_contact"][facets == i]
            part = dict(rear, faces=glass.tolist(), other=partner.tolist())
            if i == 0:
                params["patches"][0] = part
            else:
                params["patches"].append(part)
                params["friction_heat_to_faces"].append(friction_fraction)
                for step in params["steps"]:
                    step["support_m"].append([0., 0., 0.])
                    if "rotation_rad" in step:
                        step["rotation_rad"].append([0., 0., 0.])
    if case["order"] == 2:
        heat.pop("fixed_K")
        heat.pop("nodal_power_W")
        heat["fluxes"] = fluxes
        params["relaxation"] = 1.
    resolved = dict(kind="surface_contact", **params, metadata=dict(sources=sources))
    if stops or "solid_stops" in params["steps"][0]:
        resolved["metadata"]["sources"] = deepcopy(sources)
    if stops:
        resolved["metadata"]["solid_stops"] = stops
    ledger = None
    if remesh_from is not None:
        from .quadratic_remesh import transfer
        ledger = transfer(remesh_from["case"], remesh_from["contact"], resolved)
        resolved = ledger.pop("case")
        # Previous steps run on local clocks. Keep the resolved contact case
        # replayable on its own while reporting elapsed time across rebuilds.
        offset = remesh_from.get("remesh", {}).get("offset_s", 0.)
        ledger["offset_s"] = offset + ledger["previous_end_s"]
    contact = (solve(resolved) if levels is None and sweep is None
               else _refine_stops(resolved, solve, levels, sweep, from_zero))
    return resolved, contact, ledger


def _sleeve(params, rim, *, contact, moves_m, friction_fraction, rotation_rad=None, shell=None):
    """One independently moving support on all polygonal side faces."""
    if {"faces", "other"} & set(contact) or "bath_K" not in contact:
        raise ValueError("give sleeve contact with bath_K on the automatic outer rim")
    count = len(params["steps"])
    if rotation_rad is None:
        rotation_rad = [[0., 0., 0.] for _ in range(count)]
    if np.shape(moves_m) != (count, 3) or np.shape(rotation_rad) != (count, 3):
        raise ValueError("give one xyz sleeve translation and optional rotation per interval")
    params["patches"].append(dict(faces=rim.tolist(), **contact))
    params["friction_heat_to_faces"].append(friction_fraction)
    for step, move, angle in zip(params["steps"], moves_m, rotation_rad):
        step["support_m"].append(move)
        step["rotation_rad"] = [[0., 0., 0.], angle]
    if shell is not None:
        _extrude(params, 1, **shell)


def _radial(points, layers, height_m):
    direction = points.copy()
    direction[:, 2] = 0.
    direction /= np.linalg.norm(direction, axis=1)[:, None]
    return points+np.linspace(0., height_m, layers+1)[:, None, None]*direction


def _flange(x, ids, rim, shell):
    """Match the sleeve bottom triangles, sharing the barrel's outer top ring."""
    side = np.unique(rim)
    ring = np.intersect1d(side, ids)
    layers = shell["layers"]
    if type(layers) is not int or layers < 1:
        raise ValueError("positive integer sleeve layers required")
    rings = _radial(x[ring], layers, shell["height_m"])
    extra = rings[1:].reshape(-1, 3)
    # The first ring is shared with the back band. Successive rings are new.
    barrel = np.r_[np.searchsorted(ids, ring), len(ids)+np.arange(len(extra))]
    sleeve = np.searchsorted(side, ring)+len(side)*np.arange(layers+1)[:, None]
    triangles = []
    lower = set(ring)
    for face in np.sort(rim, axis=1):
        # Only rim triangles with a lower edge contribute. Sleeve prisms
        # use the diagonal from the smaller inner to the larger outer ID.
        edge = [i for i in face if i in lower]
        if len(edge) == 2:
            i, j = np.searchsorted(ring, edge)
            n = len(ring)
            for k in range(layers):
                u, v = i+k*n, j+k*n
                triangles.extend([[u,v,v+n], [u,u+n,v+n]])
    return extra, len(x)+barrel[triangles], sleeve.ravel()[triangles]


def _extrude(params, index, *, height_m, layers, material, conductivity_W_mK,
             capacity_J_m3K, initial_K, conductance_W_m2K, extension=None, radial_bands=None,
             sector_splits=None):
    """Extrude the rear band in -z or the rim radially outward, pairing interface nodes."""
    if (type(layers) is not int or layers < 1 or not 0 < height_m < np.inf
            or not 0 < initial_K < np.inf):
        raise ValueError("give positive support height_m, integer layers and initial_K")
    patch = params["patches"][index]
    if sector_splits is not None and radial_bands is None:
        raise ValueError("sector_splits requires radial_bands")
    if "interior_level" in patch and radial_bands is None:
        raise ValueError("omit interior_level for a deformable support with paired nodes")
    solid = params["structure"]
    heat = params["thermal"]
    x = np.asarray(solid["nodes_m"])
    ids, inverse = np.unique(np.asarray(patch["faces"]).ravel(), return_inverse=True)
    faces = inverse.reshape(-1,3)
    points = x[ids]
    if radial_bands is not None:
        if (index or extension is not None or solid["order"] != 2
                or (np.ptp(points[:,2]) and sector_splits is None)
                or type(radial_bands) is not int or radial_bands < 1):
            raise ValueError("radial_bands needs flat P2 or faceted bands with sector_splits, positive count and no flange")
        # Keep both polygon boundaries. Rebuild the intervening rings
        # independently of glass band count and glass diagonals.
        radii = np.linalg.norm(points[:,:2], axis=1)
        nt = int(np.isclose(radii, min(radii), rtol=1e-13, atol=0.).sum())
        rings = points[np.argsort(radii)].reshape(-1, nt, 3)
        if not np.ptp(points[:, 2]):
            rings = rings[[0, -1]]
        order = np.argsort(np.arctan2(rings[:, :, 1], rings[:, :, 0]), axis=1)
        rings = rings[np.arange(len(rings))[:, None], order]
        if sector_splits is not None:
            splits = sector_splits
            if type(splits) is int:
                splits = [splits]*nt
            if (not isinstance(splits, list) or len(splits) != nt
                    or any(type(k) is not int or k < 1 for k in splits)):
                raise ValueError("sector_splits needs positive counts per glass sector")
            # Start at +x. Subdivide chords so the domains and contact area
            # survive a rebuild, including across the final sector seam.
            rings = np.asarray(rings)
            rings = np.roll(rings, -np.argmax(rings[0,:,0]), axis=1)
            start = np.repeat(np.arange(nt), splits)
            t = np.concatenate([np.arange(k)/k for k in splits])[:,None]
            rings = rings[:,start]+t*(rings[:,(start+1)%nt]-rings[:,start])
            nt = len(start)
        points = np.vstack([*(np.linspace(a, b, radial_bands+1)[:-1].reshape(-1, 3)
                              for a, b in zip(rings, rings[1:])), rings[-1]])
        a = np.arange(nt*radial_bands*(len(rings)-1))
        b = a+1-nt*((a+1)%nt == 0)
        faces = np.vstack((np.column_stack((a,a+nt,b)), np.column_stack((b,a+nt,b+nt))))
        patch["nonmatching"] = True
    top = len(x)+faces
    patch["other"] = top.tolist()
    if extension is not None:
        extra, rear, side = _flange(x, ids, *extension)
        top = np.vstack((top, rear))
        points = np.vstack((points, extra))
    count = len(points)
    if index == 1:
        stack = _radial(points, layers, height_m)
    else:
        stack = points+np.linspace(0., height_m, layers+1)[:,None,None]*[0.,0.,-1.]
    xyz = stack.reshape(-1,3)
    cells = []
    # Sorting fixes the same diagonal on every shared prism side.
    for j in range(layers):
        for a,b,c in np.sort(top,axis=1)+j*count:
            d,e,f = a+count,b+count,c+count
            cells.extend([[a,b,c,f],[a,b,e,f],[a,d,e,f]])
    nodes = np.vstack((x,xyz))
    cells = np.array(cells)
    reverse = np.linalg.det(nodes[cells[:,1:]]-nodes[cells[:,:1]]) < 0
    cells[reverse] = cells[reverse][:,[1,0,2,3]]
    base = top+layers*count
    fixed = (3*np.unique(base)[:,None]+np.arange(3)).ravel().tolist()
    solid.update(nodes_m=nodes.tolist(), tetrahedra=solid["tetrahedra"]+cells.tolist(),
                 materials=solid["materials"]+[material], fixed=solid["fixed"]+fixed,
                 material_ids=solid["material_ids"]+[len(solid["materials"])]*len(cells))
    for step in params["steps"]:
        move = step["support_m"][index]
        if np.shape(move) != (3,):
            raise ValueError("give one xyz support translation per interval")
        step["support_m"][index] = [0., 0., 0.]
        angle = [0., 0., 0.]
        if index == 1:
            angle = step["rotation_rad"][index]
            step["rotation_rad"][index] = [0., 0., 0.]
        motion = move + np.cross(angle, nodes[np.unique(base)])
        step.setdefault("prescribed_m", []).extend([i, u] for i, u in zip(fixed, motion.ravel().tolist()))
    heat.update(initial_K=list(heat["initial_K"])+[initial_K]*len(xyz),
                nodal_power_W=heat["nodal_power_W"]+[0.]*len(xyz),
                conductivity_W_mK=list(heat["conductivity_W_mK"])+[conductivity_W_mK],
                capacity_J_m3K=list(heat["capacity_J_m3K"])+[capacity_J_m3K],
                baths=heat.get("baths", [])+[dict(faces=base.tolist(), temperature_K=patch.pop("bath_K"),
                                                  conductance_W_m2K=conductance_W_m2K)])
    if extension is not None:
        # The sleeve is extruded immediately after this solid.
        return rear, len(nodes)+side
