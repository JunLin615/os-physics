"""Compile named, perfectly bonded cuboids into an auditable solid case."""
import numpy as np
from scipy.spatial import cKDTree
from . import assembly, mesh, solid


def _perforate(grid, holes):
    """Cut open rectangular z channels at grid lines and remove orphan vertices."""
    if not isinstance(holes, list):
        raise ValueError("holes requires a list of xy fraction rectangles")
    if not holes:
        return
    nx, ny, nz = grid["shape"]
    counts = np.array([nx, ny])
    boxes = []
    for hole in holes:
        rect = np.asarray(hole, float)
        cells = rect*counts if rect.shape == (2, 2) else None
        if (cells is None or not np.isfinite(cells).all() or
                np.any(abs(cells-np.rint(cells)) > 1e-10) or
                np.any(np.rint(cells[0]) <= 0) or np.any(np.rint(cells[1]) >= counts) or
                np.any(np.rint(cells[0]) >= np.rint(cells[1]))):
            raise ValueError("align interior holes with xy mesh lines")
        lo, hi = np.rint(cells)
        if any(np.all(np.maximum(a, lo) <= np.minimum(b, hi)) for a, b in boxes):
            raise ValueError("holes cannot touch or overlap")
        boxes.append((lo, hi))
    # Integer grid coordinates avoid loss of precision for translated solids.
    ij = np.indices((nx+1, ny+1, nz+1))[:2].reshape(2, -1, order="F").T

    def retained(elements):
        elements = np.asarray(elements)
        centers = ij[elements].mean(axis=1)
        keep = np.ones(len(elements), bool)
        for lo, hi in boxes:
            keep &= ~np.all((lo < centers) & (centers < hi), axis=1)
        return elements[keep]

    cells = retained(grid["tetrahedra"])
    ids = np.unique(cells)
    index = np.full(len(ij), -1)
    index[ids] = np.arange(len(ids))
    grid["nodes_m"] = np.asarray(grid["nodes_m"])[ids].tolist()
    grid["tetrahedra"] = index[cells].tolist()
    for side, triangles in grid["faces"].items():
        active = index[retained(triangles)]
        grid["faces"][side] = active.tolist()
        grid["node_sets"][side] = np.unique(active).tolist()


def _wall(grid, spec, hole, side):
    """Find complete tetrahedron facets by integer coordinates on a channel wall."""
    holes = spec.get("holes", [])
    if (type(hole) is not int or not 0 <= hole < len(holes)
            or side not in ("x+", "x-", "y+", "y-")):
        raise ValueError("use a valid hole_index and an outward x or y face")
    axis = "xy".index(side[0])
    shape = np.asarray(spec["shape"])
    corners = np.rint(np.asarray(holes[hole])*shape[:2]).astype(int)
    # The lower coordinate wall points along the positive axis into the hole.
    level = corners[int(side[1] == "-"), axis]
    xyz = np.asarray(grid["nodes_m"])
    ij = np.rint((xyz-spec["origin_m"])/spec["size_m"]*shape).astype(int)
    cells = np.asarray(grid["tetrahedra"])
    other = 1-axis
    on = ((ij[:, axis] == level) & (ij[:, other] >= corners[0, other])
          & (ij[:, other] <= corners[1, other]))
    mask = on[cells]
    selected = mask.sum(axis=1) == 3
    faces = cells[selected][mask[selected]].reshape(-1, 3)
    expected = 2*shape[2]*(corners[1, other]-corners[0, other])
    if len(faces) != expected:
        raise ValueError("unresolved hole wall, check mesh coordinates")
    a, b, c = xyz[faces].transpose(1, 0, 2)
    flip = (np.cross(b-a, c-a)[:, axis] > 0) != (side[1] == "+")
    faces[flip] = faces[flip, ::-1]
    return faces


def _area(points, triangles):
    a, b, c = np.asarray(points)[triangles].transpose(1, 0, 2)
    return float(np.linalg.norm(np.cross(b-a, c-a), axis=1).sum()/2)


def _initial(spec, structure, tolerance_m):
    """Sample a shared rectilinear field after snapping bonded nodes."""
    from scipy.interpolate import RegularGridInterpolator

    points = np.asarray(structure["nodes_m"])
    if not isinstance(spec, dict):
        if type(spec) not in (int, float) or not np.isfinite(spec) or spec <= 0:
            raise ValueError("provide a positive uniform initial_K or a rectilinear field")
        return [spec]*len(points)
    if (set(spec) != {"frame", "axes_m", "values_K"}
            or spec["frame"] != structure["frame"]):
        raise ValueError("initial_K requires matching frame, axes_m and values_K")
    axes = spec["axes_m"]
    if not isinstance(axes, dict) or not axes or set(axes)-set("xyz"):
        raise ValueError("initial_K axes_m requires a subset of x, y, z")
    grids, query = [], []
    for i, name in enumerate("xyz"):
        if name not in axes:
            continue
        grid = np.asarray(axes[name], float)
        if (grid.ndim != 1 or len(grid) < 2 or not np.isfinite(grid).all()
                or np.any(np.diff(grid) <= 0)):
            raise ValueError(f"initial_K requires increasing finite {name} coordinates")
        q = points[:, i]
        if q.min() < grid[0]-tolerance_m or q.max() > grid[-1]+tolerance_m:
            raise ValueError(f"initial_K missing coverage on {name}, need [{q.min()}, {q.max()}] m")
        grids.append(grid)
        query.append(q.clip(grid[0], grid[-1]))
    values = np.asarray(spec["values_K"], float)
    if (values.shape != tuple(map(len, grids)) or not np.isfinite(values).all()
            or np.any(values <= 0)):
        raise ValueError("initial_K requires positive finite values_K in active xyz order")
    return RegularGridInterpolator(grids, values)(np.column_stack(query)).tolist()


def _thermal(structure, materials, anchors, tolerance_m, *, conductivity_W_mK,
             fixed_K, reference_K, observe, absorption, illuminated=None,
             thermal_baths=None, radiation=None, thermometers=None, conductivity_law=None,
             times_s=None, initial_K=None, capacity_J_m3K=None, power_scale=None, pose_indices=None,
             capacity_law=None, thermal_interfaces=(), additional_sources=None, snapshot_indices=None, stop_crossings=None, stop_feedback=None, stop_windows=None,
             flux_jump_count=0, heat_sections=None, thermal_straps=None, isothermal_groups=()):
    def anchor(name):
        if name not in anchors:
            raise ValueError(f"unknown thermal anchor {name}")
        return anchors[name]

    def surface(name):
        if "triangles" not in anchor(name):
            raise ValueError(f"thermal anchor {name} requires an exterior face")
        return anchor(name)["triangles"]

    def boundaries(specs):
        return [dict(faces=surface(name), **spec) for name, spec in (specs or {}).items()]

    def material_values(values, label):
        if not isinstance(values, dict) or set(values) != set(materials):
            raise ValueError(f"{label} must cover exactly the named materials")
        return [values[name] for name in materials]

    def sensor(anchor, **spec):
        return dict(faces=surface(anchor), **spec)

    def interface(a, b, **spec):
        return dict(a=surface(a), b=surface(b), **spec)

    def additional(absorption=None, illuminated=None, power_scale=None, surface_flux=None, joule=None):
        if joule is not None:
            if any(v is not None for v in (surface_flux, absorption, illuminated)):
                raise ValueError("joule cannot include other sources")
            spec = dict(joule)
            spec["conductivity_S_m"] = material_values(spec["conductivity_S_m"], "conductivity_S_m")
            fixed = {}
            for name, value in spec["fixed_V"].items():
                for node in anchor(name)["nodes"]:
                    if fixed.setdefault(str(node), value) != value:
                        raise ValueError(f"conflicting fixed_V at anchor {name}, node {node}")
            spec["fixed_V"] = fixed
            return dict(joule=spec, power_scale=power_scale)
        if surface_flux is not None:
            if absorption is not None or illuminated is not None:
                raise ValueError("choose surface_flux or absorption with illuminated")
            spec = dict(surface_flux)
            spec["faces"] = surface(spec.pop("anchor"))
            if "power_W" in spec:
                power = spec.pop("power_W")
                if (set(spec)-{"source", "faces"} or type(power) not in (int, float)
                        or not np.isfinite(power)):
                    raise ValueError("use finite uniform power_W alone for surface_flux")
                spec["inward_W_m2"] = power/_area(structure["nodes_m"], spec["faces"])
            return dict(surface_flux=spec,power_scale=power_scale)
        if ("calculation" in absorption) != (illuminated is None):
            raise ValueError("specify illuminated face only for surface absorption")
        return dict(absorption=absorption, triangles=[] if illuminated is None else surface(illuminated),
                    power_scale=power_scale)

    extras = {}
    if isothermal_groups:
        extras["isothermal_groups"] = [anchor(name)["nodes"] for name in isothermal_groups]
    if thermal_straps is not None:
        def port(name):
            nodes = anchor(name)["nodes"]
            if len(nodes) > 1 and name not in isothermal_groups:
                raise ValueError(f"strap port {name} needs point anchor or isothermal group")
            return nodes[0]

        def strap(a,b,conductance_W_K):
            return dict(a=port(a), b=port(b), conductance_W_K=conductance_W_K)

        extras["thermal_straps"] = {name: strap(**spec) for name,spec in thermal_straps.items()}
    if heat_sections is not None:
        extras["heat_sections"] = heat_sections
    if flux_jump_count != 0 or type(flux_jump_count) is not int:
        extras["flux_jump_count"] = flux_jump_count
    if additional_sources is not None:
        extras["additional_sources"] = {name: additional(**spec)
                                        for name, spec in additional_sources.items()}
    if thermal_interfaces:
        extras["thermal_interfaces"] = [interface(**spec) for spec in thermal_interfaces]
    if stop_windows is not None:
        extras["stop_windows"] = stop_windows
    if stop_feedback is not None:
        if not isinstance(stop_feedback,dict) or "stop_index" not in anchor(stop_feedback.get("stop")):
            raise ValueError("stop_feedback needs a named stop")
        extras["stop_feedback"] = dict(stop_feedback,stop=anchor(stop_feedback["stop"])["stop_index"])
    if stop_crossings is not None:
        if not isinstance(stop_crossings,dict):
            raise ValueError("stop_crossings requires named requests")
        requests = {}
        for name,spec in stop_crossings.items():
            if not isinstance(spec,dict) or "stop_index" not in anchor(spec.get("stop")):
                raise ValueError("stop_crossings requires a stop anchor")
            requests[name] = dict(spec,stop=anchor(spec["stop"])["stop_index"])
        extras["stop_crossings"] = requests
    if snapshot_indices is not None:
        extras["snapshot_indices"] = snapshot_indices
    if thermometers is not None:
        extras["thermometers"] = {name: sensor(**spec) for name, spec in thermometers.items()}
    if conductivity_law is not None:
        extras["conductivity_law"] = {key: material_values(values, key)
                                      for key, values in conductivity_law.items()}
    if capacity_law is not None:
        extras["capacity_law"] = {key: material_values(values, key)
                                  for key, values in capacity_law.items()}
    if times_s is not None:
        extras.update(times_s=times_s, initial_K=_initial(initial_K, structure, tolerance_m),
                      capacity_J_m3K=material_values(capacity_J_m3K, "capacity_J_m3K"),
                      power_scale=power_scale, pose_indices=pose_indices)
    elif any(value is not None for value in (initial_K, capacity_J_m3K, power_scale, pose_indices)):
        raise ValueError("provide times_s for named pulse inputs")
    fixed = {}
    for name, value in fixed_K.items():
        for node in anchor(name)["nodes"]:
            if fixed.setdefault(str(node), value) != value:
                raise ValueError(f"conflicting fixed_K at anchor {name}, node {node}")
    # Suppress only interpolation roundoff at prescribed nodes.
    if times_s is not None:
        for node, value in fixed.items():
            if isinstance(value, list):
                if not value:
                    raise ValueError("empty fixed_K history")
                value = value[0]
            if abs(extras["initial_K"][int(node)]-value) <= 8*np.spacing(float(value)):
                extras["initial_K"][int(node)] = value
    if (absorption is None or "calculation" in absorption) != (illuminated is None):
        raise ValueError("specify illuminated face only for surface absorption")
    surface(observe)
    return dict(structure=structure, fixed_K=fixed, reference_K=reference_K,
                conductivity_W_mK=material_values(conductivity_W_mK, "conductivity_W_mK"),
                observe=anchor(observe)["nodes"], absorption=absorption,
                triangles=[] if illuminated is None else surface(illuminated),
                thermal_baths=boundaries(thermal_baths), radiation=boundaries(radiation),
                tolerance_m=tolerance_m, **extras)


def _tractions(faces, coordinates, spec):
    if not isinstance(spec, dict):
        if np.shape(spec) != (3,):
            raise ValueError("provide xyz traction_Pa or an affine law")
        return [[tri, spec] for tri in faces.tolist()]
    if set(spec) != {"origin_m", "value_Pa", "gradient_Pa_m"}:
        raise ValueError("traction_Pa needs origin_m, value_Pa and gradient_Pa_m")
    origin, value, gradient = (np.asarray(spec[k], float)
                               for k in ("origin_m", "value_Pa", "gradient_Pa_m"))
    if (origin.shape != (3,) or value.shape != (3,) or gradient.shape != (3,3)
            or not all(np.isfinite(a).all() for a in (origin, value, gradient))):
        raise ValueError("traction_Pa needs finite xyz vectors and a 3x3 gradient_Pa_m")
    values = value + (coordinates[faces]-origin) @ gradient.T
    return [[tri, load] for tri, load in zip(faces.tolist(), values.tolist())]


def _window(name, face, faces, x, bounds, tolerance):
    """Resolve a global rectangle only when each edge lies on a grid line."""
    box = np.asarray(bounds, float)
    axis = "xyz".index(face[0])
    if (box.shape != (2, 3) or not np.isfinite(box).all()
            or box[0, axis] != box[1, axis]
            or np.any(np.delete(box[1]-box[0], axis) <= 2*tolerance)):
        raise ValueError(f"{name} needs ordered window_m corners in its face plane")
    points = x[faces]
    selected = faces[np.all((points >= box[0]-tolerance) & (points <= box[1]+tolerance),
                            axis=(1, 2))]
    if not len(selected):
        raise ValueError(f"{name} window_m contains no full triangles, check frame and grid")
    ids = np.unique(selected)
    actual = np.array([x[ids].min(axis=0), x[ids].max(axis=0)])
    if np.max(abs(actual-box)) > tolerance:
        raise ValueError(f"{name} align window_m to the grid, resolved {actual.tolist()}")
    a, b, c = x[selected].transpose(1, 0, 2)
    areas = np.linalg.norm(np.cross(b-a, c-a), axis=1)/2
    center = np.average((a+b+c)/3, weights=areas, axis=0)
    return selected, ids, dict(area_m2=float(areas.sum()), centroid_m=center.tolist(),
                               bounds_m=actual.tolist())


def solve(parts, materials, bonds, anchors, frame, tolerance_m, source,
          gravity_m_s2=(0,0,0), order=1, thermal=None, mirrors=None, mirror_axes="",
          traction_jump_count=0, force_sections=None, strain_gauges=None, named_midpoints=False, energy_audit=False,
          pressure_checks=None):
    """Resolve named faces and point anchors after each rebuild."""
    if not parts or not source or tolerance_m < 0:
        raise ValueError("specify parts, source and a nonnegative tolerance_m")
    grids, offsets = {}, {}
    nodes, cells, labels, owners = [], [], [], []
    for name, spec in parts.items():
        if not name or set(spec)-{"holes"} != {"shape","size_m","origin_m","material"}:
            raise ValueError("named parts need shape, size_m, origin_m and material")
        grid = mesh.solve(spec["shape"], spec["size_m"], frame, spec["origin_m"], mirror_axes)
        _perforate(grid, spec.get("holes", []))
        material = spec["material"]
        if material not in materials:
            raise ValueError(f"unknown material on {name}")
        lo = np.array(spec["origin_m"])
        hi = lo + spec["size_m"]
        for other, old in grids.items():
            start = np.asarray(old["origin_m"])
            if np.all(np.minimum(hi, start+old["size_m"])-np.maximum(lo,start) > tolerance_m):
                raise ValueError(f"overlap between {other} and {name}")
        offsets[name] = len(nodes)
        grids[name] = grid
        cells.extend(np.asarray(grid["tetrahedra"])+len(nodes))
        labels.extend([list(materials).index(material)]*len(grid["tetrahedra"]))
        owners.extend([name]*len(grid["tetrahedra"]))
        nodes.extend(grid["nodes_m"])
    points = np.array(nodes)
    parent = list(range(len(nodes)))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def face_ids(part, side):
        return np.array(grids[part]["node_sets"][side])+offsets[part]

    used = set()
    for a,fa,b,fb in bonds:
        if (a == b or fa[0] != fb[0] or fa == fb or (a,fa) in used or (b,fb) in used):
            raise ValueError("bond distinct parts once on opposing faces")
        left, right = face_ids(a,fa), face_ids(b,fb)
        matches = cKDTree(points[right]).query_ball_point(points[left], tolerance_m)
        if (len(left) != len(right) or any(len(ids)!=1 for ids in matches)
                or len({ids[0] for ids in matches}) != len(right)):
            raise ValueError(f"nonconforming bond {a}/{fa} to {b}/{fb}, check mesh and tolerance")
        if parts[a].get("holes") or parts[b].get("holes"):
            # Removing a single brick can leave every corner node in place.
            mapping = {i: right[m[0]]-offsets[b] for i, m in zip(left, matches)}
            triangles = {tuple(sorted(mapping[i+offsets[a]] for i in tri))
                         for tri in grids[a]["faces"][fa]}
            if triangles != {tuple(sorted(tri)) for tri in grids[b]["faces"][fb]}:
                raise ValueError("holes must match across bonded faces")
        for i, match in zip(left,matches):
            j = right[match[0]]
            parent[root(i)] = root(j)
        used.update([(a,fa),(b,fb)])
    roots, index = np.unique([root(i) for i in range(len(nodes))], return_inverse=True)
    coordinates = points[roots]
    shift = np.linalg.norm(coordinates[index]-points, axis=1)
    if shift.max() > tolerance_m:
        raise ValueError("chained bonds exceed tolerance")
    fixed, resolved, tractions = set(), {}, []
    stops = []
    rollers = []
    prescribed = []
    foundations = []
    force = np.zeros_like(coordinates)
    for name,entry in anchors.items():
        part = entry["part"]
        if set(entry)-{"hole_index","part","face","point_m","traction_Pa","pressure_Pa","force_N","load_N","fixed_axes","displacement_m","expected_bounds_m","foundation","window_m","roller","stop"}:
            raise ValueError(f"unknown anchor setting on {name}")
        if ("point_m" in entry) == ("face" in entry):
            raise ValueError(f"provide a point or face for {name}")
        window = {}
        if "force_N" in entry:
            vector = np.asarray(entry["force_N"], float)
            if ("face" not in entry or {"pressure_Pa", "traction_Pa"} & entry.keys()
                    or vector.shape != (3,) or not np.isfinite(vector).all()):
                raise ValueError("use finite xyz force_N alone on a face")
        if "hole_index" in entry and "face" not in entry:
            raise ValueError("hole_index requires a face")
        if "window_m" in entry and "face" not in entry:
            raise ValueError(f"window_m requires a face on {name}")
        if "face" in entry:
            face = entry["face"]
            wall = "hole_index" in entry
            if (not wall and (part,face) in used) or "load_N" in entry:
                raise ValueError(f"use an exterior face and traction_Pa for {name}")
            if wall:
                triangles = _wall(grids[part], parts[part], entry["hole_index"], face)
                faces = index[triangles+offsets[part]]
                ids = np.unique(faces)
            else:
                ids = index[face_ids(part,face)]
                faces = index[np.array(grids[part]["faces"][face])+offsets[part]]
            if "window_m" in entry:
                faces, ids, window = _window(name, face, faces, coordinates,
                                             entry["window_m"], tolerance_m)
            if wall:
                window.update(hole_index=entry["hole_index"], face=face,
                              bounds_m=[coordinates[ids].min(axis=0).tolist(),
                                        coordinates[ids].max(axis=0).tolist()])
            if parts[part].get("holes"):
                window["area_m2"] = _area(coordinates, faces)
            if "stop" in entry:
                stop = entry["stop"]
                if not isinstance(stop,dict) or "faces" in stop:
                    raise ValueError(f"provide stop parameters only for {name}")
                stops.append(dict(faces=faces.tolist(),**stop))
            if "foundation" in entry:
                spring = entry["foundation"]
                if not isinstance(spring, dict) or "faces" in spring:
                    raise ValueError(f"provide foundation stiffness only for {name}")
                foundations.append(dict(faces=faces.tolist(), **spring))
            if "force_N" in entry:
                area = _area(coordinates, faces)
                traction = (vector/area).tolist()
                window.update(area_m2=area, traction_Pa=traction)
                tractions.extend(_tractions(faces, coordinates, traction))
            if "pressure_Pa" in entry:
                pressure = entry["pressure_Pa"]
                if "traction_Pa" in entry or type(pressure) not in (float, int) or not np.isfinite(pressure):
                    raise ValueError(f"provide a finite scalar pressure_Pa alone for {name}")
                tractions.extend([[face.tolist(), dict(pressure_Pa=pressure)] for face in faces])
            if "traction_Pa" in entry:
                tractions.extend(_tractions(faces, coordinates, entry["traction_Pa"]))
        else:
            target = np.asarray(entry["point_m"])
            if "stop" in entry or "foundation" in entry or "traction_Pa" in entry or "pressure_Pa" in entry or target.shape != (3,):
                raise ValueError(f"use xyz point and load_N for {name}")
            candidates = index[offsets[part]:offsets[part]+len(grids[part]["nodes_m"])]
            ids = candidates[np.linalg.norm(coordinates[candidates]-target,axis=1)<=tolerance_m]
            if len(ids)!=1:
                raise ValueError(f"{name} matches {len(ids)} nodes on {part}")
            if "load_N" in entry:
                if np.shape(entry["load_N"]) != (3,):
                    raise ValueError("provide xyz load_N")
                force[ids] += entry["load_N"]
        if "expected_bounds_m" in entry:
            expected = np.asarray(entry["expected_bounds_m"], float)
            actual = np.array([coordinates[ids].min(axis=0), coordinates[ids].max(axis=0)])
            if (expected.shape != (2, 3) or not np.isfinite(expected).all()
                    or np.max(abs(actual-expected)) > tolerance_m):
                raise ValueError(f"anchor {name} differs from expected_bounds_m, resolved {actual.tolist()}")
        for axis in entry.get("fixed_axes",[]):
            if type(axis) is not int or not 0<=axis<3:
                raise ValueError("fixed_axes uses 0,1,2")
            fixed.update(3*int(i)+axis for i in ids)
        if "displacement_m" in entry:
            values = entry["displacement_m"]
            if not isinstance(values, list) or len(values) != 3 or all(v is None for v in values):
                raise ValueError(f"provide xyz displacement_m with null for unspecified axes on {name}")
            prescribed.extend([3*int(i)+axis, v] for i in ids
                              for axis,v in enumerate(values) if v is not None)
        resolved[name] = dict(part=part, nodes=ids.tolist(), points_m=coordinates[ids].tolist(), **window)
        if "stop" in entry:
            resolved[name]["stop_index"] = len(stops)-1
        if "roller" in entry:
            guide = entry["roller"]
            if not isinstance(guide,dict) or "vertices" in guide:
                raise ValueError(f"provide roller normal and optional travel_m on {name}")
            resolved[name]["roller_index"] = len(rollers)
            rollers.append(dict(vertices=ids.tolist(),**guide))
        if "foundation" in entry:
            resolved[name]["foundation_index"] = len(foundations)-1
        if (window or thermal is not None or mirrors or strain_gauges or "foundation" in entry or "stop" in entry) and "face" in entry:
            resolved[name]["triangles"] = faces.tolist()
    structure = dict(nodes_m=coordinates.tolist(), tetrahedra=index[cells].tolist(),
                     material_ids=labels, materials=list(materials.values()), fixed=sorted(fixed),
                     loads_N=force.tolist(), gravity_m_s2=gravity_m_s2, tractions=tractions,
                     frame=frame, order=order)
    if strain_gauges is not None:
        def grid(anchor, axis, footprint=None, offset_rad=None, calibration=None):
            if anchor not in resolved or "triangles" not in resolved[anchor]:
                raise ValueError("strain gauge needs an exterior face anchor")
            result = dict(faces=resolved[anchor]["triangles"], axis=axis)
            if calibration is not None:
                result["calibration"] = calibration
            if offset_rad is not None:
                result["offset_rad"] = offset_rad
            if footprint is not None:
                result["footprint"] = footprint
            return result
        structure["strain_gauges"] = {name:grid(**spec) for name,spec in strain_gauges.items()}
    if force_sections is not None:
        structure["force_sections"] = force_sections
    if traction_jump_count != 0 or type(traction_jump_count) is not int:
        structure["traction_jump_count"] = traction_jump_count
    if energy_audit is not False:
        structure["energy_audit"] = energy_audit
    if type(named_midpoints) is not bool:
        raise ValueError("named_midpoints requires a boolean")
    if named_midpoints and order == 2:
        from ._anchor_forces import named_axes
        structure["midpoint_axes"] = named_axes(anchors,resolved,structure["tetrahedra"])
    if stops:
        structure["stops"] = stops
    if rollers:
        structure["rollers"] = rollers
    if prescribed:
        structure["prescribed_m"] = prescribed
    if foundations:
        structure["foundations"] = foundations
    temperatures = None
    if thermal is None:
        kind, model = "solid", structure
        fields = solid.solve(**model)
        motion = fields
    else:
        kind = "assembly"
        model = _thermal(structure, materials, resolved, tolerance_m, **thermal)
        fields = assembly.solve(**model)
        motion = fields["structure"]
        temperatures = np.asarray(fields["temperature_K"])
    for name, anchor in resolved.items():
        for support in ("stop", "roller", "foundation"):
            if support+"_index" not in anchor:
                continue
            index = anchor[support+"_index"]
            key = support+"_resultants"
            anchor[support+"_resultant"] = motion[key][index]
            if "snapshots" in fields:
                history = []
                previous = None
                for row in sorted(fields["snapshots"], key=lambda row: row["index"]):
                    reading = dict(index=row["index"], time_s=row["time_s"],
                                   **row["structure"][key][index])
                    if "energy_J" in reading:
                        energy = reading["energy_J"]
                        reading["interval_work_on_solid_J"] = None if previous is None else previous-energy
                        previous = energy
                    history.append(reading)
                anchor[support+"_history"] = history
        if "displacement_m" in anchors[name]:
            vertices = set(anchor["nodes"])
            total = np.array(motion["cartesian_reaction_N" if rollers else "reaction_N"])[anchor["nodes"]].sum(axis=0)
            for edge, force in zip(motion.get("mid_edges", ()), motion.get("mid_cartesian_reaction_N" if rollers else "mid_reaction_N", ())):
                if vertices.issuperset(edge):
                    total += force
            anchor["reaction_N"] = [float(total[j]) if v is not None else None
                                    for j,v in enumerate(anchors[name]["displacement_m"])]
        ids = anchor["nodes"]
        anchor["mean_displacement_m"] = np.mean(np.array(motion["displacement_m"])[ids], axis=0).tolist()
        if temperatures is not None:
            if "triangles" in anchor:
                faces = np.asarray(anchor["triangles"])
                a, b, c = coordinates[faces].transpose(1, 0, 2)
                area = np.linalg.norm(np.cross(b-a, c-a), axis=1)/2
                anchor["area_m2"] = float(area.sum())
                anchor["mean_temperature_K"] = float(np.average(temperatures[faces].mean(axis=1),
                                                                 weights=area))
            else:
                anchor["mean_temperature_K"] = float(temperatures[ids[0]])
    if mirrors is not None:
        from .mirror import evaluate, history as mirror_history
        if not isinstance(mirrors, dict):
            raise ValueError("mirrors maps face anchor names to wavelengths in metres")
        for name, wavelength in mirrors.items():
            if name not in resolved or "triangles" not in resolved[name]:
                raise ValueError(f"mirror {name} requires an exterior face anchor")
            settings = dict(wavelength) if isinstance(wavelength,dict) else dict(wavelength_m=wavelength)
            exposures = settings.pop("exposures_s",None)
            if (set(settings)-{"gaussian"} != {"wavelength_m"}
                    or ("gaussian" in settings and not isinstance(settings["gaussian"],dict))):
                raise ValueError("mirror settings require wavelength_m and optional gaussian")
            triangles,side = resolved[name]["triangles"],anchors[name]["face"]
            resolved[name]["mirror"] = evaluate(coordinates,triangles,motion,side,**settings)
            if "snapshots" in fields:
                resolved[name].update(mirror_history(coordinates,triangles,side,fields["snapshots"],
                                                     settings,exposures))
            elif exposures is not None:
                raise ValueError("mirror exposures_s requires thermal snapshot_indices")
    if pressure_checks is not None:
        from ._pressure import check, impulse
        if not isinstance(pressure_checks, dict):
            raise ValueError("pressure_checks maps stop anchor names to settings")
        for name, settings in pressure_checks.items():
            if name not in resolved or "stop_index" not in resolved[name]:
                raise ValueError(f"pressure check requires a stop on {name}")
            anchor = resolved[name]
            stop = stops[anchor["stop_index"]]
            if isinstance(settings, dict) and "time_panels" in settings:
                settings = settings.copy()
                panels = settings.pop("time_panels")
                center = settings.pop("impulse_center", False)
                final = check(stop, coordinates, motion, settings)
                final["history"] = impulse(stop, coordinates, fields, final, panels, center)
                anchor["pressure_check"] = final
            else:
                anchor["pressure_check"] = check(stop, coordinates, motion, settings)
    from ._anchor_forces import groups, reactions
    layout = groups(anchors,resolved,coordinates,motion,named_midpoints)
    cartesian = reactions(layout,motion)
    if "snapshots" in fields:
        cartesian["history"] = [dict(index=row["index"],time_s=row["time_s"],
                                     **reactions(layout,row["structure"]))
                                for row in sorted(fields["snapshots"],key=lambda row:row["index"])]
    return dict(source=source, anchors=resolved, cartesian=cartesian, max_snap_m=float(shift.max()), cell_parts=owners,
                case=dict(kind=kind, metadata=dict(source=source), **model), fields=fields)
