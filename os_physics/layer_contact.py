"""Resolve a perforated component stack into separate solids and frictional seats."""
import numpy as np

from . import component, import_contact, mesh, parts, solve as run


def build(*, frame, source, size_m, shape, layers, materials, interfaces, fixtures, thermal,
          stages, holes=None, friction_heat_to_faces=None, gravity_m_s2=None, footprints=None,
          _bindings=None):
    stack = component.build(frame, source, size_m, shape, layers, materials, {}, holes=holes)
    if not isinstance(source, str) or not source.strip() or len(interfaces) != len(layers)-1 or not interfaces:
        raise ValueError("give source and one law per adjacent layer pair")
    if footprints is not None:
        if not isinstance(footprints, dict) or set(footprints)-set(stack["parts"]):
            raise ValueError("key footprints by layer name")
        for name, spec in footprints.items():
            if not isinstance(spec, dict) or set(spec)-{"origin_m", "size_m", "shape", "holes"}:
                raise ValueError("give xy origin_m, size_m, shape or local holes per footprint")
            block = stack["parts"][name]
            for key in ("origin_m", "size_m", "shape"):
                if key in spec:
                    if np.shape(spec[key]) != (2,):
                        raise ValueError(f"give xy {key} per footprint")
                    block[key][:2] = spec[key]
            if "holes" in spec:
                block["holes"] = spec["holes"]
    points, cells, ids = [], [], []
    faces, ranges = {}, {}
    for name, block in stack["parts"].items():
        grid = mesh.solve(block["shape"], block["size_m"], frame, block["origin_m"])
        parts._perforate(grid, block.get("holes", []))
        offset = len(points)
        points.extend(grid["nodes_m"])
        ranges[name] = [offset, len(points)]
        cells.extend((offset+np.asarray(grid["tetrahedra"])).tolist())
        ids.extend([list(materials).index(block["material"])]*len(grid["tetrahedra"]))
        for side, triangles in grid["faces"].items():
            faces[name, side] = (offset+np.asarray(triangles)).tolist()
        for i in range(len(block.get("holes", []))):
            walls = []
            for side in ("x+", "x-", "y+", "y-"):
                wall = (offset+parts._wall(grid, block, i, side)).tolist()
                faces[name, i, side] = wall
                walls.extend(wall)
            faces[name, i, "all"] = walls
    fixed, restraints, baths, springs = [], {}, {}, []
    for fixture in fixtures:
        key = tuple(fixture["face"])
        if key not in faces or set(fixture)-{"face", "fixed_axes", "fixed_K", "stiffness_N_m3"}:
            raise ValueError("give layer face and fixed axes, temperature or guide stiffness")
        nodes = np.unique(faces[key]).tolist()
        if "fixed_axes" in fixture:
            axes = fixture["fixed_axes"]
            if key in restraints or any(type(k) is not int or k not in range(3) for k in axes):
                raise ValueError("give fixed axes 0,1,2 once per face")
            restraints[key] = [3*i+k for i in nodes for k in axes]
            fixed.extend(restraints[key])
        if "fixed_K" in fixture:
            for i in nodes:
                if baths.setdefault(str(i), fixture["fixed_K"]) != fixture["fixed_K"]:
                    raise ValueError("conflicting fixture temperature")
        if "stiffness_N_m3" in fixture:
            springs.append(dict(faces=faces[key], stiffness_N_m3=fixture["stiffness_N_m3"]))
    structure = dict(frame=frame, nodes_m=points, tetrahedra=cells, material_ids=ids,
                     materials=list(materials.values()), fixed=sorted(set(fixed)))
    if gravity_m_s2 is not None:
        structure["gravity_m_s2"] = gravity_m_s2
    patches = [dict(faces=faces[top, "z-"], other=faces[base, "z+"], nonmatching=True, **law)
               for (base, _, top, _), law in zip(stack["bonds"], interfaces)]
    if "fixed_K" in thermal:
        raise ValueError("set fixed_K on fixtures")
    heat = dict(thermal, fixed_K=baths)
    if "coolant_streams" in thermal:
        from ._wall_coolant import resolve
        heat["coolant_streams"] = resolve(thermal["coolant_streams"], faces, holes=True)
    heat.setdefault("nodal_power_W", [0.]*len(points))
    for key in ("conductivity_W_mK", "capacity_J_m3K"):
        if key in thermal:
            if set(thermal[key]) != set(materials):
                raise ValueError(f"give {key} by material")
            heat[key] = [thermal[key][m] for m in materials]
    if "initial_K" in thermal:
        initial = thermal["initial_K"]
        if set(initial) != set(ranges):
            raise ValueError("give initial_K by layer")
        heat["initial_K"] = [initial[name] for name, (a, b) in ranges.items() for _ in range(b-a)]
    steps = [import_contact._step(np.asarray(points), restraints, faces, **row) for row in stages]
    if _bindings is not None:
        from copy import deepcopy
        _bindings.update(faces=[[list(key), value] for key, value in faces.items()],
                         fixtures=deepcopy(fixtures))
    return dict(kind="surface_contact", structure=structure, patches=patches, thermal=heat,
                steps=steps, foundations=springs, friction_heat_to_faces=friction_heat_to_faces,
                metadata=dict(source=source, layer_nodes=ranges, material_names=list(materials)))


def _rectangles(block):
    origin = np.asarray(block["origin_m"][:2])
    size = np.asarray(block["size_m"][:2])
    yield 1, origin, origin+size
    for lo, hi in block.get("holes", []):
        yield -1, origin+size*lo, origin+size*hi


def _spin(angle):
    """Positive rotation of row vectors about +z."""
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[c, s], [-s, c]])


def _center(spec):
    return spec["origin_m"] + .5*np.asarray(spec["size_m"])


def _turned(spec):
    center = _center(spec)
    for sign, lo, hi in _rectangles(spec):
        vertices = np.array([lo, [hi[0], lo[1]], hi, [lo[0], hi[1]]])
        xy = center + (vertices-center) @ _spin(spec["yaw"])
        for ids in ([0, 1, 2], [0, 2, 3]):
            yield sign, xy[ids]


def _common(a, b, allow_empty=False):
    # Inclusion-exclusion is exact for nonintersecting holes within each layer.
    area = sum(sa*sb*np.prod(np.maximum(0., np.minimum(ha, hb)-np.maximum(la, lb)))
               for sa, la, ha in _rectangles(a) for sb, lb, hb in _rectangles(b))
    if a.get("yaw") or b.get("yaw"):
        from .overlap import _clip
        area = sum(sa*sb*weight for sa, left in _turned(a) for sb, right in _turned(b)
                   for weight, _ in _clip(left, right))
    if area <= 0 and not allow_empty:
        raise ValueError("travel requires positive overlap at every seat")
    return max(0., float(area))


def _residence(points, delta, footprint):
    """Fraction since last geometric entry, tracing upper sites backwards."""
    if np.ndim(delta) == 2:
        center = _center(footprint)
        rotation = _spin(-footprint["yaw"])
        points = center + (points-center) @ rotation
        delta = delta @ rotation
    velocity = np.broadcast_to(delta, points.shape)
    residence = np.ones(len(points))
    for sign, lo, hi in _rectangles(footprint):
        enter, leave = np.zeros(len(points)), np.ones(len(points))
        for k, speed in enumerate(velocity.T):
            moving = speed != 0
            if sign < 0:
                # Motion along a hole rim does not traverse the void.
                outside = (points[:, k] <= lo[k]) | (points[:, k] >= hi[k])
                leave[outside & ~moving] = 0.
            a = (points[moving, k]-lo[k])/speed[moving]
            b = (points[moving, k]-hi[k])/speed[moving]
            enter[moving] = np.maximum(enter[moving], np.minimum(a, b))
            leave[moving] = np.minimum(leave[moving], np.maximum(a, b))
        if sign > 0:
            residence = np.clip(leave, 0., 1.)
        else:
            residence = np.minimum(residence, np.where(enter < leave, enter, 1.))
    return residence


def _motion(name, footprints, travel, previous):
    spec = footprints[name]
    last = previous["summary"][0]
    delta = np.subtract(travel.get(name, [0.,0.]), last["travel_m"].get(name, [0.,0.]))
    spin = _spin(spec["yaw"] - last["yaw_rad"].get(name, 0.))
    end = _center(spec)
    start = end-delta
    return spin, start, end


def _recover_shear(xy, upper, lower, seat, stages, rate, time, turns, travel):
    """Most recent covered median region in upper material coordinates."""
    from .contact_chart import sample_anchors

    if turns:
        center = _center(turns[upper])-travel.get(upper,[0.,0.])
        xy = (xy-center) @ _spin(-turns[upper]["yaw"])
    traction = np.zeros_like(xy)
    undecayed = np.zeros_like(xy)
    missing = np.ones(len(xy),bool)
    recovered = np.zeros(len(xy),bool)
    for age,stage in enumerate(reversed(stages)):
        if not missing.any():
            break
        data = stage["result"]
        mask = np.asarray(data["patch_index"],int) == seat
        if not mask.any():
            continue
        state = data["history"][0]
        summary = stage["summary"][0]
        shift = summary["travel_m"].get(upper,[0.,0.])
        samples = np.asarray(data["sample_m"])[mask,:2].reshape(-1,3,2)-shift
        if turns:
            samples = (samples-center) @ _spin(-summary["yaw_rad"][upper])
        triangles = 2*samples-samples.mean(axis=1,keepdims=True)
        shear = np.asarray(state["shear_Pa"])[mask,:2]
        if turns:
            shear = shear @ _spin(turns[lower]["yaw"]-summary["yaw_rad"][lower])
        active = np.asarray(state["pressure_Pa"])[mask] > 0
        indices = np.flatnonzero(missing)
        values,source = sample_anchors(xy[indices],triangles,shear,np.ones(len(shear),bool))
        # A covered but unloaded step clears older history.
        missing[indices[source>=0]] = False
        if age:
            hit = (source>=0) & active[source]
            recovered[indices[hit]] = True
            undecayed[indices[hit]] = values[hit]
            traction[indices[hit]] = values[hit]*np.exp(-rate*(time-summary["time_s"]))
    if missing.any() and "restart_bindings" in stages[0]:
        from ._wear_domain import sample_saved
        values, hit = sample_saved(xy[missing], upper, lower, seat,
                                   stages[0]["restart_bindings"], turns)
        restored = np.flatnonzero(missing)[hit]
        recovered[restored] = True
        undecayed[restored] = values[hit]
        traction[restored] = values[hit]*np.exp(-rate*time)
    return traction,recovered,undecayed


def _carry(case, names, travel, previous, charts, project_shear, entry, trace_normal, turns,
           memory=None):
    from . import contact_chart, surface_contact

    mesh = case["structure"]
    labels, weights, normals, _, _, jump, points, _ = surface_contact._interfaces(
        np.asarray(mesh["nodes_m"]), mesh["tetrahedra"], case["patches"], True, mesh["frame"])
    anchors = np.zeros_like(points)
    work, report = [], []
    if previous:
        old = previous["result"]
        row = old["history"][0]
        last = previous["summary"][0]["travel_m"]
        # Relax newly covered locations at the previous elastic configuration.
        old_jump = jump @ np.asarray(row["structure"]["displacement_m"])
        anchors[:, :2] = old_jump[:, :2]
        residence = np.ones(len(points))
    else:
        last = {}
    for j, (a, b) in enumerate(zip(names, names[1:])):
        ids = np.flatnonzero(labels == j)
        upper = np.subtract(travel.get(b, [0.,0.]), last.get(b, [0.,0.]))
        lower = np.subtract(travel.get(a, [0.,0.]), last.get(a, [0.,0.]))
        if previous:
            mask = np.asarray(old["patch_index"], int) == j
            samples = np.asarray(old["sample_m"]).reshape(-1, 3)[mask, :2].reshape(-1, 3, 2)
            triangles = 2*samples-samples.mean(axis=1, keepdims=True)
            prior = np.asarray(row["anchor_m"]).reshape(-1, 3)[mask, :2]
            closed = np.asarray(row["pressure_Pa"])[mask] > 0
            energy = row["resultants"][j]["cumulative_slip_work_J"]
        elif charts[j] is not None:
            triangles, prior, closed, energy = contact_chart.seat_history(**charts[j])
        else:
            work.append(0.)
            report.append(dict(carried_m2=0., prior_J=0.))
            continue
        xy = points[ids, :2]
        donor_xy = xy-upper
        delta = np.broadcast_to(upper-lower, xy.shape)
        if not previous and turns:
            # The chart describes the unplaced upper face. Its spring
            # vectors live in the original lower tangent frame.
            center = _center(turns[b])
            donor_xy = center-upper + (xy-center) @ _spin(-turns[b]["yaw"])
            prior = prior @ _spin(turns[a]["yaw"])
            # Rotate the lower point about its own translated center.
            lower_center = _center(turns[a])
            delta = xy-(lower_center+(donor_xy+lower-lower_center) @ _spin(turns[a]["yaw"]))
        if previous and turns:
            upper_spin, u0, u1 = _motion(b, turns, travel, previous)
            lower_spin, l0, l1 = _motion(a, turns, travel, previous)
            donor_xy = u0 + (xy-u1) @ upper_spin.T
            delta = xy - (l1 + (donor_xy-l0) @ lower_spin)
            prior = prior @ lower_spin
            old_jump[ids, :2] = old_jump[ids, :2] @ lower_spin
            anchors[ids, :2] = old_jump[ids, :2]
        values, source = contact_chart.sample_anchors(donor_xy, triangles, prior, closed)
        keep = source >= 0
        audit = {}
        if previous and entry is not None:
            fraction = _residence(xy, delta if turns else upper-lower, entry[a])
            fresh = fraction < 1.
            keep &= ~fresh
            anchors[ids[fresh], :2] -= fraction[fresh, None]*delta[fresh]
            audit.update(entered_m2=float(weights[ids[fresh]].sum()),
                         residence_fraction=fraction.tolist())
        if previous and project_shear:
            from ._seat_transfer import project
            shear = np.asarray(row["shear_Pa"]).reshape(-1, 3)[mask, :2]
            destination = donor_xy
            if turns:
                # Compare moments at the new world coordinates of the upper
                # material, transporting the traction in the lower frame.
                triangles = u1 + (triangles-u0) @ upper_spin
                shear = shear @ lower_spin
                destination = xy
            projected, audit["projection"] = project(
                triangles, shear, destination, weights[ids], keep if entry is not None or memory is not None else None)
            if turns:
                audit["projection"]["coordinates"] = "current_world_xy"
            anchors[ids, :2] += projected/case["patches"][j]["kt_Pa_m"]
            anchors[ids[keep], :2] -= delta[keep]
        else:
            anchors[ids[keep], :2] = values[keep]-delta[keep]
        if previous and memory is not None:
            stages, rate, time = memory
            traction, restored, undecayed = _recover_shear(
                xy-travel.get(b,[0.,0.]), b, a, j, stages, rate, time, turns, travel)
            restored &= ~keep
            anchors[ids[restored],:2] += traction[restored]/case["patches"][j]["kt_Pa_m"]
            area = weights[ids[restored]]
            audit["reentered_m2"] = float(area.sum())
            # Compare both energies on the same returning quadrature area.
            factor = area/(2*case["patches"][j]["kt_Pa_m"])
            before = float(factor @ np.sum(undecayed[restored]**2,axis=1))
            after = float(factor @ np.sum(traction[restored]**2,axis=1))
            audit.update(reentry_initial_J=before, reentry_stored_J=after,
                         reentry_relaxation_J=before-after)
        if previous and trace_normal:
            residence[ids] = fraction
            old_jump[ids, :2] -= delta
            anchors[ids[~keep], :2] = old_jump[ids[~keep], :2]
            # Carry the donor spring extension and effective gap exactly,
            # even when the destination interpolates another lower facet.
            donor = source[keep]
            patch = case["patches"][j]
            traction = np.asarray(row["shear_Pa"]).reshape(-1, 3)[mask][donor]
            if project_shear:
                traction[:, :2] = projected[keep]
            elif turns:
                traction[:, :2] = traction[:, :2] @ lower_spin
            old_jump[ids[keep]] = anchors[ids[keep]]-traction/patch["kt_Pa_m"]
            gap = np.asarray(row["effective_gap_m"])[mask][donor]
            if "wear_gap_m" in row:
                gap -= np.asarray(row["wear_gap_m"])[mask][donor]
            old_jump[ids[keep]] += normals[ids[keep]]*(
                gap-patch.get("gap_m", 0.)+patch.get("preload_Pa", 0.)/patch["kn_Pa_m"])[:, None]
        work.append(energy)
        report.append(dict(carried_m2=float(weights[ids[keep]].sum()), prior_J=energy, **audit))
    case["contact_state"] = dict(ordered=True, frame=mesh["frame"], sample_m=points.tolist(),
                                 patch_index=labels.tolist(), normal=normals.tolist(),
                                 anchor_m=anchors.tolist(), cumulative_J=work)
    if previous and trace_normal and len(points):
        case["contact_state"].update(previous_jump_m=old_jump.tolist(),
                                     residence_fraction=residence.tolist())
    return report, jump


def _departures(case, previous, names, footprints, travel, report):
    """Trace prior upper samples forward to the first lower edge or hole."""
    old = previous["result"]
    last = previous["summary"][0]["travel_m"]
    labels = np.asarray(old["patch_index"], int)
    xy = np.asarray(old["sample_m"]).reshape(-1, 3)[:, :2]
    fractions = np.ones(len(labels))
    shifts = np.zeros((len(labels), 3))
    spins = []
    for j, (a, b) in enumerate(zip(names, names[1:])):
        upper = np.subtract(travel.get(b, [0.,0.]), last.get(b, [0.,0.]))
        lower = np.subtract(travel.get(a, [0.,0.]), last.get(a, [0.,0.]))
        mask = labels == j
        # Express the starting site in the final lower footprint's frame.
        if "yaw" in footprints[a]:
            top, u0, u1 = _motion(b, footprints, travel, previous)
            bottom, l0, l1 = _motion(a, footprints, travel, previous)
            start = l1 + (xy[mask]-l0) @ bottom
            shifts[mask, :2] = u1 + (xy[mask]-u0) @ top - start
            fractions[mask] = _residence(start, -shifts[mask, :2], footprints[a])
            spins.append(bottom.tolist())
        else:
            shifts[mask, :2] = upper-lower
            fractions[mask] = _residence(xy[mask]+lower, lower-upper, footprints[a])
        report[j].update(exit_fraction=fractions[mask].tolist(),
                         exited_m2=float(np.asarray(old["weight_m2"])[mask & (fractions < 1)].sum()))
    if np.any(fractions < 1):
        row = old["history"][0]
        case["contact_state"]["departure"] = dict(
            nodes_m=previous["case"]["structure"]["nodes_m"], sample_m=old["sample_m"],
            overlap_m2=previous["summary"][0]["overlap_m2"],
            displacement_m=row["structure"]["displacement_m"], anchor_m=row["anchor_m"],
            sample_shift_m=shifts.tolist(), fraction=fractions.tolist(), spins=spins)


def _turn_cuts(specs, start, end, angles, finish, scans):
    """Bracket vertex/edge crossings in the other body's co-rotating frame."""
    from scipy.optimize import brentq

    grid = np.linspace(0.,1.,scans+1)
    centers = np.array([_center(s) for s in specs])
    for k in range(len(specs)-1):
        for a,b in ((k,k+1),(k+1,k)):
            offset = centers[a]-centers[b]+start[a]-start[b]
            speed = (end[a]-start[a])-(end[b]-start[b])
            def local(t):
                alpha,beta = angles[[a,b]]+t*(finish-angles)[[a,b]]
                return ((offset+t*speed) @ _spin(-beta)
                        + vertices @ _spin(alpha-beta) + centers[b])

            for _,low,high in _rectangles(specs[a]):
                vertices = np.array([low,high,[low[0],high[1]],[high[0],low[1]]])-centers[a]
                points = np.array([local(t) for t in grid])
                for _,lo,hi in _rectangles(specs[b]):
                    for edge in (lo,hi):
                        gap = points-edge
                        # Include exact grid zeros when approached from off the line.
                        mask = (np.sign(gap[:-1]) != np.sign(gap[1:]))
                        for j,v,axis in zip(*np.where(mask)):
                            root = brentq(lambda t:local(t)[v,axis]-edge[axis],
                                          grid[j],grid[j+1],xtol=1e-15)
                            other = 1-axis
                            if lo[other] <= local(root)[v,other] <= hi[other]:
                                yield root


def _contains(point, rectangles):
    _, low, high = rectangles[0]
    return (np.all(low <= point) and np.all(point <= high)
            and not any(np.all(lo < point) and np.all(point < hi)
                        for _, lo, hi in rectangles[1:]))


def _visits(local, rectangles, scans):
    """Open spans of positive duration, including motion along the rim."""
    from scipy.optimize import brentq

    grid = np.linspace(0., 1., (scans or 1)+1)
    points = np.array([local(t) for t in grid])
    roots = {0., 1.}
    for _, lo, hi in rectangles:
        for edge in (lo, hi):
            signs = np.sign(points-edge)
            for j, axis in zip(*np.where(signs[:-1] != signs[1:])):
                roots.add(float(brentq(lambda t: local(t)[axis]-edge[axis],
                                      grid[j], grid[j+1], xtol=1e-15)))
    cuts = sorted(roots)
    for start, end in zip(cuts, cuts[1:]):
        if _contains(local((start+end)*.5), rectangles):
            yield start, end


def residence(layer, sites_m):
    """Track upper material sites over lower solids along the prescribed path.

    Key xy sites by upper layer in unplaced assembly coordinates. Ignores
    elastic displacement, normal separation and thermal expansion.
    """
    names = [item["name"] for item in layer["layers"]]
    travel = layer["travel_m"]
    times = layer["thermal"]["times_s"]
    yaw = layer.get("yaw_rad")
    scans = layer.get("yaw_scans") if yaw is not None else None
    if (not travel or len(times) != len(travel)+1 or times[0] != 0
            or not np.isfinite(times).all() or np.any(np.diff(times)<=0)):
        raise ValueError("give increasing times_s from zero and travel_m per interval")
    if yaw is not None and (len(yaw) != len(travel) or type(scans) is not int or scans < 2):
        raise ValueError("give yaw_rad per interval and yaw_scans >= 2")
    if not isinstance(sites_m, dict) or not sites_m or set(sites_m)-set(names[1:]):
        raise ValueError("key sites_m by upper layer")
    if any(not isinstance(row, dict) or set(row)-set(names) for row in (*travel, *(yaw or []))):
        raise ValueError("key motion by layer")
    specs = {}
    for name in names:
        spec = dict(size_m=layer["size_m"], origin_m=[0.,0.], holes=layer.get("holes") or [])
        spec.update((layer.get("footprints") or {}).get(name, {}))
        specs[name] = spec
    reports = {}
    for upper, sites in sites_m.items():
        lower = names[names.index(upper)-1]
        low, high = specs[lower], specs[upper]
        rectangles = list(_rectangles(low))
        c0, c1 = _center(low), _center(high)
        offsets = np.asarray([[row.get(n,[0.,0.]) for n in (lower, upper)] for row in travel], float)
        angles = np.zeros((len(travel), 2))
        if yaw is not None:
            angles = np.asarray([[row.get(n, 0.) for n in (lower, upper)] for row in yaw], float)
        if (offsets.shape != (len(travel),2,2) or not np.isfinite(offsets).all()
                or angles.shape != (len(travel),2) or not np.isfinite(angles).all()):
            raise ValueError("give finite xy translations and yaw angles")
        relative = c1-c0 + (offsets[:,1]-offsets[:,0])
        xy = np.asarray(sites, float)
        if (xy.ndim != 2 or xy.shape[1] != 2 or not len(xy) or not np.isfinite(xy).all()
                or any(not _contains(p, list(_rectangles(high))) for p in xy)):
            raise ValueError("give finite xy sites on the upper solid")
        reports[upper] = []
        for point in xy:
            spans = []
            for i, (start, end) in enumerate(zip(times, times[1:])):
                old = max(i-1, 0)
                def local(f):
                    if yaw is None:
                        shift = offsets[old]+f*(offsets[i]-offsets[old])
                        return point+(shift[1]-shift[0])
                    offset = relative[old]+f*(relative[i]-relative[old])
                    a,b = angles[old]+f*(angles[i]-angles[old])
                    return c0 + offset @ _spin(-a) + (point-c1) @ _spin(b-a)

                for left, right in _visits(local, rectangles, scans):
                    t0 = start if left == 0 else start+left*(end-start)
                    t1 = end if right == 1 else start+right*(end-start)
                    if spans and spans[-1][1] == t0:
                        spans[-1][1] = t1
                    else:
                        spans.append([t0, t1])
            lengths = [b-a for a,b in spans]
            reports[upper].append(dict(site_m=point.tolist(), lower=lower, intervals_s=spans,
                                       reentries=max(0, len(spans)-1), total_s=sum(lengths),
                                       longest_s=max(lengths, default=0.),
                                       current_s=lengths[-1] if spans and spans[-1][1]==times[-1] else 0.))
    return reports


def _path(job, names, travels, times, subdivisions, yaw=None, scans=None, history=None):
    """Split relative affine motion at all changes of rectangle edge order."""
    if subdivisions is not None and (type(subdivisions) is not int or subdivisions < 2):
        raise ValueError("travel_substeps must be an integer >= 2")
    edges = {}
    specs = []
    for name in (names if subdivisions else []):
        spec = dict(size_m=job["size_m"], origin_m=[0., 0.], holes=job.get("holes") or [])
        spec.update((job.get("footprints") or {}).get(name, {}))
        specs.append(spec)
        if yaw is not None:
            continue
        edges[name] = np.array([p for _, lo, hi in _rectangles(spec) for p in (lo, hi)])
    for i, travel in enumerate(travels):
        if not isinstance(travel, dict) or set(travel)-set(names):
            raise ValueError("key travel_m by layer name")
        end = np.array([travel.get(n, [0., 0.]) for n in names], float)
        if end.shape != (len(names), 2) or not np.isfinite(end).all():
            raise ValueError("give finite xy travel_m")
        cuts = [0., 1.]
        splits = 1
        if i and subdivisions:
            splits = subdivisions
            if history:
                cuts.extend((t-times[i])/(times[i+1]-times[i])
                            for rows in history.values() for row in rows
                            for interval in row["intervals_s"] for t in interval
                            if times[i] < t < times[i+1])
            if scans:
                angles = np.array([[row.get(n,0.) for n in names] for row in yaw[i-1:i+1]])
                cuts.extend(_turn_cuts(specs,start,end,*angles,scans))
            for k, (a, b) in enumerate(zip(names, names[1:]) if edges else []):
                gap = (edges[a][:, None]+start[k])-(edges[b]+start[k+1])
                speed = (end[k+1]-start[k+1])-(end[k]-start[k])
                for axis in np.flatnonzero(speed):
                    roots = gap[..., axis]/speed[axis]
                    cuts.extend(roots[(roots > 0) & (roots < 1)].tolist())
        # Merge coincident geometric events before generating thermal clocks.
        last = 0.
        for stop in sorted(cuts):
            if stop != 1. and (stop-last < 1e-13 or 1.-stop < 1e-13):
                continue
            for f in np.linspace(last, stop, splits+1)[1:]:
                pose = travel
                if f < 1:
                    # Interpolate from the nearer end to reduce cancellation at exit.
                    xy = start+f*(end-start) if f <= .5 else end+(1-f)*(start-end)
                    pose = dict(zip(names, xy.tolist()))
                t = None if times is None else (times[i+1] if f == 1 else
                                               times[i]+f*(times[i+1]-times[i]))
                yield i, float(f), pose, t
            last = stop
        start = end


def _coolant_path(job, travel, subdivisions, yaw, scans, clock, history=None):
    """Insert pump switches without changing any existing geometric cuts."""
    names = [layer["name"] for layer in job["layers"]]
    times = job["thermal"]["times_s"]
    if len(times) != len(travel)+1 or len(travel) != len(job["stages"]):
        raise ValueError("give one travel_m map and one thermal interval per stage")
    previous = 0.
    for i, f, pose, t in _path(job, names, travel, times, subdivisions, yaw, scans, history):
        for switch in clock[np.searchsorted(clock, previous, "right"):np.searchsorted(clock, t)]:
            fraction = float((switch-times[i])/(times[i+1]-times[i]))
            location = pose
            if i and subdivisions:
                location = {name: ((1-fraction)*np.asarray(travel[i-1].get(name, [0.,0.]))
                                   +fraction*np.asarray(travel[i].get(name, [0.,0.]))).tolist()
                            for name in names}
            yield i, fraction, location, float(switch)
        yield i, f, pose, t
        previous = t


def _local_work(step, jump, previous):
    # Scatter each sample's work once to each material surface. No heat split here.
    work = np.asarray(step["result"]["history"][0]["slip_work_J"])
    fields = {}
    for name, sign in (("upper", 1), ("lower", -1)):
        values = (sign*jump).maximum(0).T @ work
        if "departure" in step["result"]["history"][0]:
            values += step["result"]["history"][0]["departure"][name+"_J"]
        if previous:
            values += previous["material_work_J"][name]
        fields[name] = values.tolist()
    step["material_work_J"] = fields


def _wear_depth(case, volumes):
    """Lump the complete material faces, including temporarily uncovered nodes."""
    xyz = np.asarray(case["structure"]["nodes_m"])
    depth = np.zeros(len(xyz))
    for side, key in (("upper", "faces"), ("lower", "other")):
        faces = np.vstack([p[key] for p in case["patches"]])
        a, b, c = xyz[faces].transpose(1, 0, 2)
        thirds = np.linalg.norm(np.cross(b-a, c-a), axis=1)/6
        area = np.bincount(faces.ravel(), weights=np.repeat(thirds, 3), minlength=len(xyz))
        ids = area > 0
        depth[ids] += np.asarray(volumes[side])[ids]/area[ids]
    return depth.tolist()


def solve(*, travel_m=None, travel_substeps=None, allow_detach=False, carry_friction=False,
          initial_charts=None, project_shear=False, trace_entry=False, trace_normal=False,
          trace_exit=False, yaw_rad=None, yaw_scans=None, coolant_times_s=None,
          residence_sites_m=None, site_memory=None, reentry_rate_per_s=None,
          wear_m3_J=None, wear_feedback=False, **job):
    """Return each resolved case and history, with optional absolute layer travel."""
    if type(carry_friction) is not bool or (carry_friction and travel_m is None):
        raise ValueError("carry_friction requires travel_m and a boolean")
    if type(project_shear) is not bool or (project_shear and not carry_friction):
        raise ValueError("project_shear requires carry_friction and a boolean")
    if type(trace_entry) is not bool or (trace_entry and not carry_friction):
        raise ValueError("trace_entry needs carry_friction")
    if type(trace_normal) is not bool or (trace_normal and not trace_entry):
        raise ValueError("trace_normal requires trace_entry")
    if type(trace_exit) is not bool or (trace_exit and not trace_entry):
        raise ValueError("trace_exit requires trace_entry")
    if initial_charts is not None and (not carry_friction or len(initial_charts) != len(job["interfaces"])):
        raise ValueError("provide one initial chart or null per seat with carry_friction")
    if type(allow_detach) is not bool or (allow_detach and travel_m is None):
        raise ValueError("allow_detach requires travel_m and a boolean")
    if travel_substeps is not None and travel_m is None:
        raise ValueError("travel_substeps requires travel_m")
    if yaw_scans is not None and (type(yaw_scans) is not int or yaw_scans<2
                                  or yaw_rad is None or travel_substeps is None):
        raise ValueError("yaw_scans requires integer >=2, yaw_rad and travel_substeps")
    if yaw_rad is not None:
        if travel_m is None:
            raise ValueError("yaw_rad requires travel_m")
        if len(yaw_rad) != len(travel_m):
            raise ValueError("give one yaw_rad map per stage")
    if reentry_rate_per_s is not None:
        rate_value = reentry_rate_per_s
        if (not carry_friction or initial_charts is not None or
                trace_normal or "times_s" not in job["thermal"] or
                type(rate_value) not in (int,float) or not np.isfinite(rate_value) or rate_value < 0):
            raise ValueError("give nonnegative reentry_rate_per_s with timed unseeded "
                             "carry_friction without trace_normal")
    if type(wear_feedback) is not bool or (wear_feedback and wear_m3_J is None):
        raise ValueError("wear_feedback requires a boolean and wear_m3_J when enabled")
    if wear_m3_J is not None:
        if (not carry_friction or not isinstance(wear_m3_J,dict) or set(wear_m3_J)!={"upper","lower"}
                or any(type(v) not in (int,float) or not np.isfinite(v) or v<0 for v in wear_m3_J.values())):
            raise ValueError("give nonnegative upper and lower wear_m3_J with carry_friction")
    if site_memory is not None:
        if residence_sites_m is None or not carry_friction or initial_charts is not None:
            raise ValueError("site_memory requires unseeded carry_friction and residence_sites_m")
        if not isinstance(site_memory, dict) or set(site_memory)-{"rate_per_s"}:
            raise ValueError("site_memory accepts only rate_per_s")
        rate = site_memory.get("rate_per_s")
        if rate is not None and (type(rate) not in (float, int) or not np.isfinite(rate) or rate < 0):
            raise ValueError("expected nonnegative finite rate_per_s")
    history = None
    if residence_sites_m is not None:
        if travel_substeps is None or "times_s" not in job["thermal"]:
            raise ValueError("residence_sites_m needs timed travel_substeps")
        history = residence(dict(job, travel_m=travel_m, yaw_rad=yaw_rad, yaw_scans=yaw_scans),
                            residence_sites_m)
    if coolant_times_s is not None:
        if travel_m is None or not job["thermal"].get("coolant_streams"):
            raise ValueError("coolant_times_s needs travel_m and coolant streams")
        clock = np.asarray(coolant_times_s, float)
        times = job["thermal"].get("times_s")
        if (times is None or clock.ndim != 1 or len(clock)<2 or not np.isfinite(clock).all()
                or clock[0] != 0 or clock[-1] != times[-1] or np.any(np.diff(clock)<=0)):
            raise ValueError("give increasing coolant_times_s covering the thermal run")
    if travel_m is None:
        return _solve(build(**job))
    if not carry_friction and (job.get("friction_heat_to_faces") is not None
                               or any(law["mu"] for law in job["interfaces"])):
        raise ValueError("travel requires frictionless interfaces without friction heat")
    times = job["thermal"].get("times_s")
    count = len(job["stages"])
    if (not count or len(travel_m) != count or
            (times is not None and (len(times) != count+1 or times[0] != 0))):
        raise ValueError("give one travel_m map and one thermal interval per stage")
    base = job.get("footprints") or {}
    names = [layer["name"] for layer in job["layers"]]
    results = []
    domains = []
    previous_time = 0.
    previous_moves = {}
    if yaw_rad is not None:
        for row in yaw_rad:
            if (not isinstance(row, dict) or set(row)-set(names)
                    or any(type(v) not in (int, float) or not np.isfinite(v) for v in row.values())):
                raise ValueError("give finite yaw_rad keyed by layer")
    path = _path(job, names, travel_m, times, travel_substeps, yaw_rad, yaw_scans, history)
    if coolant_times_s is not None:
        path = _coolant_path(job, travel_m, travel_substeps, yaw_rad, yaw_scans, clock, history)
    for i, fraction, travel, time in path:
        if not isinstance(travel, dict) or (set(base) | set(travel))-set(names):
            raise ValueError("key footprints and travel_m by layer name")
        footprints = {}
        for name in names:
            shift = np.asarray(travel.get(name, [0., 0.]), float)
            if shift.shape != (2,) or not np.isfinite(shift).all():
                raise ValueError("give finite xy travel_m")
            spec = dict(size_m=job["size_m"], holes=job.get("holes") or [])
            spec.update(base.get(name, {}))
            spec["origin_m"] = (shift+spec.get("origin_m", [0., 0.])).tolist()
            footprints[name] = spec
        bindings = {} if wear_m3_J is not None else None
        case = build(**dict(job, footprints=footprints, stages=[job["stages"][i]]),
                     _bindings=bindings)
        if yaw_rad is not None:
            xyz = np.asarray(case["structure"]["nodes_m"])
            for name, (lo, hi) in case["metadata"]["layer_nodes"].items():
                spec = footprints[name]
                angle = yaw_rad[i].get(name, 0.)
                if i and travel_substeps and fraction < 1:
                    angle = (1-fraction)*yaw_rad[i-1].get(name, 0.) + fraction*angle
                spec["yaw"] = angle
                center = _center(spec)
                xyz[lo:hi, :2] = center + (xyz[lo:hi, :2]-center) @ _spin(angle)
            case["structure"]["nodes_m"] = xyz.tolist()
        if travel_substeps:
            step = case["steps"][0]
            target = dict(step["prescribed_m"])
            if i and fraction < 1:
                step["prescribed_m"] = [[d, (1-fraction)*previous_moves.get(d, 0.)+
                                         fraction*target.get(d, 0.)]
                                        for d in sorted(previous_moves.keys() | target.keys())]
            else:
                previous_moves = target
        for patch, a, b in zip(case["patches"], names, names[1:]):
            if patch.get("overlap_m2") is None:
                patch["overlap_m2"] = _common(footprints[a], footprints[b], allow_detach)
        if times is not None:
            if case["thermal"].get("coolant_streams"):
                from ._wall_coolant import interval_streams
                previous = results[-1]["summary"][0]["coolant_streams"] if results else None
                n, index = count, i
                if coolant_times_s is not None:
                    n, index = len(clock)-1, np.searchsorted(clock, time)-1
                case["thermal"]["coolant_streams"] = interval_streams(
                    case["thermal"]["coolant_streams"], n, index, previous)
            case["thermal"]["times_s"] = [0., time-previous_time]
            previous_time = time
            if results:
                case["thermal"]["initial_K"] = results[-1]["result"]["history"][0]["temperature_K"]
        if carry_friction:
            carry, jump = _carry(case, names, travel, results[-1] if results else None,
                               initial_charts or [None]*len(case["patches"]), project_shear,
                               footprints if trace_entry else None, trace_normal,
                               footprints if yaw_rad is not None else None,
                               (results,reentry_rate_per_s,time) if reentry_rate_per_s is not None else None)
            if wear_feedback and results:
                case["contact_state"]["wear_depth_m"] = results[-1]["material_wear_depth_m"]
            if trace_exit and results:
                _departures(case, results[-1], names, footprints, travel, carry)
        step = _solve(case)
        if carry_friction:
            _local_work(step, jump, results[-1] if results else None)
            step["summary"][0]["friction_history"] = carry
            if wear_m3_J is not None:
                step["wear_bindings"] = dict(bindings, footprints=footprints)
                step["material_wear_m3"] = {
                    side:(np.asarray(work)*wear_m3_J[side]).tolist()
                    for side,work in step["material_work_J"].items()}
                if wear_feedback:
                    step["material_wear_depth_m"] = _wear_depth(case, step["material_wear_m3"])
        if travel_substeps or coolant_times_s is not None:
            step["summary"][0].update(input_stage=i, stage_fraction=fraction)
        if times is not None:
            step["summary"][0]["time_s"] = time
        step["summary"][0].update(travel_m=travel, overlap_m2=[
            step["result"]["overlap"][str(j)]["area_m2"] for j in range(len(case["patches"]))])
        if yaw_rad is not None:
            step["summary"][0]["yaw_rad"] = {n: footprints[n]["yaw"] for n in names}
        if history:
            _site_dose(history,step,names,footprints)
        if reentry_rate_per_s is not None:
            from ._wear_domain import update
            update(domains, step, names, footprints, reentry_rate_per_s)
        results.append(step)
    result = dict(stages=results, summary=[step["summary"][0] for step in results])
    if history:
        result["residence"] = history
        if site_memory is not None:
            from ._site_path import replay
            centers = {n: _center(spec)-travel.get(n, [0., 0.]) for n, spec in footprints.items()}
            for upper, sites in history.items():
                for site in sites:
                    site["memory"] = replay(results, site, names.index(upper)-1, upper, centers, rate)
    return result


def _site_dose(history, step, names, footprints):
    """Right endpoint pressure and downward conductive heat on upper material sites."""
    from .contact_chart import sample_anchors

    result = step["result"]
    row = result["history"][0]
    end = step["summary"][0]["time_s"]
    dt = step["case"]["thermal"]["times_s"][-1]
    for name, sites in history.items():
        spec = footprints[name]
        center = _center(spec)
        shift = step["summary"][0]["travel_m"].get(name,[0.,0.])
        xy = np.asarray([s["site_m"] for s in sites])
        location = center + (xy+shift-center) @ _spin(spec.get("yaw",0.))
        patch = names.index(name)-1
        shares = step["case"].get("friction_heat_to_faces")
        upper = shares[patch] if shares is not None else None
        ids = np.flatnonzero(np.asarray(result["patch_index"]) == patch)
        samples = np.asarray(result["sample_m"]).reshape(-1,3)[ids,:2].reshape(-1,3,2)
        triangles = 2*samples-samples.mean(axis=1,keepdims=True)
        _, source = sample_anchors(location,triangles,np.zeros((len(ids),2)),np.ones(len(ids),bool))
        for site, k in zip(sites,source):
            dose = site.setdefault("dose",dict(pressed_s=0.,unmapped_s=0.,pressure_Pa_s=0.,
                                               heat_down_J_m2=0.,pressed_heat_down_J_m2=0.,
                                               slip_m=0.,slip_work_J_m2=0.,
                                               upper_friction_J_m2=0.,lower_friction_J_m2=0.,
                                               samples=[]))
            if not any(a <= end-.5*dt <= b for a,b in site["intervals_s"]):
                continue
            sample = dict(time_s=end,duration_s=dt)
            dose["samples"].append(sample)
            if k < 0:
                dose["unmapped_s"] += dt
                sample.update(status="unmapped")
                continue
            i = int(ids[k])
            pressure = row["pressure_Pa"][i]
            flux = row["heat_out_W"][i]/result["weight_m2"][i]
            work = row["slip_work_J"][i]/result["weight_m2"][i]
            slip = row["slip_m"][i]
            a = work*upper if upper is not None else 0.
            b = work-a if upper is not None else 0.
            dose["slip_m"] += slip
            dose["slip_work_J_m2"] += work
            dose["upper_friction_J_m2"] += a
            dose["lower_friction_J_m2"] += b
            sample.update(state=row["state"][i],shear_Pa=row["shear_Pa"][i],
                          anchor_m=row["anchor_m"][i],slip_m=slip,slip_work_J_m2=work,
                          cumulative_slip_work_J_m2=dose["slip_work_J_m2"],
                          upper_friction_J_m2=a,lower_friction_J_m2=b,
                          index=i,status="pressed" if pressure > 0 else "open",
                          pressure_Pa=pressure,heat_down_W_m2=flux)
            dose["heat_down_J_m2"] += flux*dt
            if pressure > 0:
                dose["pressed_s"] += dt
                dose["pressure_Pa_s"] += pressure*dt
                dose["pressed_heat_down_J_m2"] += flux*dt


def _solve(case):
    result = run(case)
    index = np.asarray(result["patch_index"], int)
    count = len(case["patches"])
    summary = []
    for row in result["history"]:
        t = np.asarray(row["temperature_K"])
        meta = case["metadata"]
        ids = meta.get("layer_node_ids") or {
            k:slice(a,b) for k,(a,b) in meta["layer_nodes"].items()}
        layers = {key: dict(min_K=float(t[i].min()), peak_K=float(t[i].max()))
                  for key, i in ids.items()}
        heat = np.bincount(index, minlength=count, weights=row["heat_out_W"])
        conductance = np.bincount(index, minlength=count, weights=row["conductance_W_K"])
        summary.append(dict(layers=layers, heat_down_W=heat.tolist(),
                            conductance_W_K=conductance.tolist(),
                            seats=row["resultants"]))
        if "coolant_streams" in row:
            summary[-1]["coolant_streams"] = row["coolant_streams"]
    return dict(case=case, result=result, summary=summary)


def worn_state(stage, *, coverage_rtol=1e-8):
    """Apply cumulative face loss once to an accepted stage, retaining P1 thermal energy."""
    from .field_store import transfer_cells

    case = stage["case"]
    structure = case["structure"]
    thermal = case["thermal"]
    capacity = np.asarray(thermal["capacity_J_m3K"],float)
    if (capacity.shape != (len(structure["materials"]),) or not np.isfinite(capacity).all()
            or np.any(capacity <= 0) or not 0 <= coverage_rtol < 1):
        raise ValueError("give constant positive volumetric capacities and coverage_rtol in [0,1)")
    reference = thermal["reference_K"]
    temperature = np.asarray(stage["result"]["history"][-1]["temperature_K"])
    xyz = np.asarray(structure["nodes_m"],float)
    worn = xyz.copy()
    cells = np.asarray(structure["tetrahedra"])
    depth = _wear_depth(case,stage["material_wear_m3"])
    for patch in case["patches"]:
        # The upper body's bottom face retreats towards +z.
        for side,sign in (("faces",1),("other",-1)):
            nodes = np.unique(patch[side])
            worn[nodes,2] += sign*np.asarray(depth)[nodes]

    def volumes(points):
        x = points[cells]
        return np.linalg.det(x[:,1:]-x[:,:1])/6

    before,after = volumes(xyz),volumes(worn)
    if not np.isfinite(after).all() or np.any(before*after <= 0):
        raise ValueError("wear collapsed or inverted a cell, remesh before continuing")
    cv = capacity[structure["material_ids"]]
    lump = np.bincount(cells.ravel(),weights=np.repeat(abs(after)*cv/4,4))
    initial = temperature.copy().astype(float)
    layers = {}
    for name,(a,b) in case["metadata"]["layer_nodes"].items():
        mask = (cells[:,0]>=a) & (cells[:,0]<b)
        material, = np.unique(cv[mask])
        old = dict(frame=structure["frame"],nodes_m=xyz[a:b].tolist(),
                   tetrahedra=(cells[mask]-a).tolist())
        new = dict(old,nodes_m=worn[a:b].tolist())
        loss = float(abs(before[mask]).sum()-abs(after[mask]).sum())
        requested = sum(sum(row[a:b]) for row in stage["material_wear_m3"].values())
        if abs(loss-requested) > coverage_rtol*abs(before[mask]).sum():
            raise ValueError("removed volume differs from wear ledger")
        local = temperature[a:b]-reference
        energy = float(material*(abs(before[mask]) @ local[cells[mask]-a].mean(axis=1)))
        retained = energy
        if not np.array_equal(worn[a:b],xyz[a:b]):
            transfer = transfer_cells(dict(mesh=old,name="rise",unit="K",values=local),
                                      new,location="nodes",nodal=True,coverage_rtol=coverage_rtol)
            initial[a:b] = reference+np.asarray(transfer["values"])
            retained = float(material*transfer["overlap_integral"])
        if not np.isfinite(initial[a:b]).all() or np.any(initial[a:b] <= 0):
            raise ValueError("invalid projected absolute temperature")
        projected = float(lump[a:b] @ (initial[a:b]-reference))
        layers[name] = dict(removed_m3=loss,requested_m3=float(requested),
                            lost_capacity_J_K=float(loss*material),removed_J=energy-retained,
                            original_J=energy,retained_J=retained,projected_J=projected,
                            projection_error_J=projected-retained)
    return dict(frame=structure["frame"],nodes_m=worn.tolist(),tetrahedra=cells.tolist(),
                material_ids=structure["material_ids"].copy(),initial_K=initial.tolist(),
                reference_K=reference,capacity_J_K=lump.tolist(),layers=layers)


def worn_case(stage, duration_s, *, refine=False, coverage_rtol=1e-8):
    """Build a held-load continuation from one accepted travel stage."""
    from copy import deepcopy

    if type(duration_s) not in (int,float) or not 0 < duration_s < np.inf or type(refine) is not bool:
        raise ValueError("give positive duration_s and boolean refine")
    case = deepcopy(stage["case"])
    heat = case["thermal"]
    if "coolant_streams" in heat or len(case["steps"]) != 1:
        raise ValueError("worn continuation needs one travel stage without coolant streams")
    state = worn_state(stage,coverage_rtol=coverage_rtol)
    mesh = case["structure"]
    original = np.asarray(mesh["nodes_m"])
    mesh["nodes_m"] = state["nodes_m"]
    heat.update(initial_K=state["initial_K"],times_s=[0.,duration_s])
    for patch in case["patches"]:
        z, = np.unique(original[np.unique(patch["faces"]+patch["other"]),2])
        patch["seat_z_m"] = float(z)
    # Same material traces and order. Never replay the incoming contact
    # state, departure work or prior wear at the new start.
    result = stage["result"]
    row = result["history"][-1]
    case["contact_state"] = dict(ordered=True, frame=mesh["frame"],
        sample_m=deepcopy(result["sample_m"]),patch_index=list(result["patch_index"]),
        normal=[[0.,0.,1.] for _ in result["sample_m"]],anchor_m=deepcopy(row["anchor_m"]),
        cumulative_J=[r["cumulative_slip_work_J"] for r in row["resultants"]])
    meta = case["metadata"]
    meta["wear_transfer"] = state["layers"]
    if refine:
        # Split affected tetrahedra about interior centroids. Exterior
        # triangles and all existing node numbers stay unchanged.
        xyz = np.asarray(mesh["nodes_m"])
        initial = np.asarray(heat["initial_K"])
        cells, materials = [], []
        extra = {k:[] for k in meta["layer_nodes"]}
        for cell,material in zip(mesh["tetrahedra"],mesh["material_ids"],strict=True):
            if np.array_equal(original[cell],xyz[cell]):
                cells.append(cell)
                materials.append(material)
                continue
            node = len(mesh["nodes_m"])
            layer = next(k for k,(a,b) in meta["layer_nodes"].items() if a <= cell[0] < b)
            extra[layer].append(node)
            mesh["nodes_m"].append(xyz[cell].mean(axis=0).tolist())
            heat["initial_K"].append(float(initial[cell].mean()))
            heat["nodal_power_W"].append(0.)
            case["steps"][0]["loads_N"].append([0.,0.,0.])
            for i in range(4):
                cells.append(cell[:i]+[node]+cell[i+1:])
                materials.append(material)
        mesh.update(tetrahedra=cells,material_ids=materials)
        meta["layer_node_ids"] = {k:list(range(a,b))+extra[k]
                                  for k,(a,b) in meta.pop("layer_nodes").items()}
    return case


def worn_path(stage, *, times_s, stages, travel_m=None, reentry_rate_per_s=None,
              coverage_rtol=1e-8, yaw_rad=None, refine_edges=False, meshes=None):
    """Recede once, refine both seat surfaces and resume with new loads, shifts and turns."""
    from ._wear_path import resume
    return resume(stage, times_s, stages, travel_m, reentry_rate_per_s, coverage_rtol, yaw_rad, refine_edges, meshes)


def wear_study(continuation, *, seed=None, stage=None):
    """Start from editable stack inputs or a previously saved wear stage."""
    if (seed is None) == (stage is None):
        raise ValueError("give either a layer_contact seed or an archived stage")
    if seed is not None:
        initial = solve(**seed)
        if not initial.get("stages"):
            raise ValueError("use a travelling seed with recorded wear stages")
        stage = initial["stages"][-1]
    return dict(initial_stage=stage, **worn_path(stage, **continuation))
