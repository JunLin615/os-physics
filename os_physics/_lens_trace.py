"""Trace through both clear polygons on reference and displaced facets."""
from collections import Counter
from itertools import combinations

import numpy as np


def _first(triangles, origin, direction, epsilon):
    a, b, c = triangles.transpose(1, 0, 2)
    u, v = b-a, c-a
    normal = np.cross(u, v)
    area = np.linalg.norm(normal, axis=1)
    if min(area) <= 0:
        raise ValueError("collapsed optical facet")
    normal /= area[:, None]
    cosine = normal @ direction
    distance = np.divide(np.sum(normal*(a-origin), axis=1), cosine,
                         out=np.zeros_like(area), where=abs(cosine)>1e-14)
    rel = origin+distance[:, None]*direction-a
    s = np.sum(np.cross(rel, v)*normal, axis=1)/area
    t = np.sum(np.cross(u, rel)*normal, axis=1)/area
    valid = (distance>epsilon) & (s>=-1e-11) & (t>=-1e-11) & (s+t<=1+1e-11)
    if not valid.any():
        return None
    i = int(np.argmin(np.where(valid, distance, np.inf)))
    ties = np.flatnonzero(valid & (abs(distance-distance[i])<=epsilon))
    return i, ties, origin+distance[i]*direction, normal[i], normal[ties]


def _bend(direction, normal, ratio):
    tangent = ratio*(direction-(direction @ normal)*normal)
    square = 1-tangent @ tangent
    if square <= 0:
        return None
    return tangent+np.copysign(np.sqrt(square), direction @ normal)*normal


def _basis(direction):
    axis = np.eye(3)[np.argmin(abs(direction))]
    first = np.cross(direction, axis)
    first /= np.linalg.norm(first)
    return np.column_stack((first, np.cross(direction, first)))


def _fresnel(incoming, outgoing, normal, ratio):
    """Power-normalized 3D transmission, incident to transmitted transverse plane."""
    s = np.cross(incoming, normal)
    norm = np.linalg.norm(s)
    s = s/norm if norm > 1e-12 else _basis(incoming)[:, 0]
    a = abs(incoming @ normal)
    b = abs(outgoing @ normal)
    scale = 2*np.sqrt(ratio*a*b)
    ts = scale/(ratio*a+b)
    tp = scale/(a+ratio*b)
    return (ts*np.outer(s, s) +
            tp*np.outer(np.cross(outgoing, s), np.cross(incoming, s)))


def _reflect(incoming, normal, ratio):
    """Specular direction and complex electric field for a lossless dielectric."""
    reflected = incoming-2*(incoming @ normal)*normal
    s = np.cross(incoming, normal)
    norm = np.linalg.norm(s)
    s = s/norm if norm > 1e-12 else _basis(incoming)[:, 0]
    a = abs(incoming @ normal)
    # Positive imaginary transmitted cosine gives evanescent decay under TIR.
    b = np.sqrt(complex(1-(ratio*norm)**2))
    rs = (ratio*a-b)/(ratio*a+b)
    rp = (a-ratio*b)/(a+ratio*b)
    matrix = (rs*np.outer(s, s) +
              rp*np.outer(np.cross(reflected, s), np.cross(incoming, s)))
    return reflected, matrix


def _response(operator, launch):
    return dict(real=operator.real.tolist(), imag=operator.imag.tolist(),
                unpolarized_fraction=float(np.linalg.norm(operator @ _basis(launch))**2/2))


def _path(case, motion, nodes, hits, index, *, wavelength_m, coefficient_per_Pa,
          max_difference_Pa, dn_per_K=0., absorption_per_m=0.):
    from ._lens_optic import _retarder
    from .transmission import _ray

    direction = np.asarray(hits[0]["direction"])
    basis = _basis(direction)
    frame = np.column_stack((basis, direction))
    cells = np.asarray(case["tetrahedra"])
    vertices = ((nodes-hits[0]["point_m"]) @ frame)[cells]
    inverse = np.linalg.inv((vertices[:, 1:]-vertices[:, :1]).transpose(0, 2, 1))
    distance = np.linalg.norm(np.subtract(hits[1]["point_m"], hits[0]["point_m"]))
    segments = _ray(vertices, inverse, cells, np.zeros(2), 0., distance, True)
    matrix = np.eye(2)
    optical = 0.
    records = []
    temperatures = np.asarray(case["delta_K"])
    deposits = {}
    depth = 0.
    for ids, a, b, fraction, i in segments:
        length = distance*fraction
        if absorption_per_m:
            # Integrate P1 shape functions against exponential power loss.
            tau = length*absorption_per_m
            absorbed = -np.expm1(-tau)
            centroid = (.5-tau/12+tau**3/720 if tau < .001
                        else 1/tau-np.exp(-tau)/absorbed)
            weights = np.maximum(a+(b-a)*centroid, 0.)
            for node, weight in zip(ids, weights/weights.sum()):
                deposits[int(node)] = deposits.get(int(node), 0.)+float(
                    weight*absorbed*np.exp(-depth))
            depth += tau
        delta = temperatures[ids]
        n = index+dn_per_K*(np.stack([a, b]) @ delta)
        if np.any(n <= 0):
            raise ValueError("nonpositive local index")
        optical += length*n.mean()
        xx, yy, zz, xy, yz, zx = motion["stress_Pa"][i]
        sigma = np.array([[xx, xy, zx], [xy, yy, yz], [zx, yz, zz]])
        transverse = basis.T @ sigma @ basis
        pair = [transverse[0,0]-transverse[1,1], 2*transverse[0,1]]
        if np.linalg.norm(pair) > max_difference_Pa:
            raise ValueError("ray exceeds max_difference_Pa")
        matrix = _retarder(*pair, np.pi*length*coefficient_per_Pa/wavelength_m) @ matrix
        records.append(dict(cell=int(i), length_m=float(length), index=n.tolist(),
                            transverse_difference_and_twice_shear_Pa=np.asarray(pair).tolist()))
    report = dict(segments=records, optical_path_m=float(optical), transverse_basis=basis.tolist())
    if deposits:
        report.update(nodes=list(deposits), absorbed_fraction=list(deposits.values()))
    return np.exp(-depth/2)*(basis @ matrix @ basis.T), report


def evaluate(case, motion, surfaces, *, source, origins_m, directions, index, ambient_index=1., path_optic=None,
             gradient=False, quadratic=False, reflections=False, dispersion=None, return_plane_z_m=None,
             return_orders=1, transmission_plane_z_m=None, external_mirror=False,
             mirror_bounces=1, mirror_radius_m=None, max_visits=4096, mirror_absorptance=0.,
             mirror_surface=None, absorption_per_m=0.):
    if (type(absorption_per_m) not in (int, float) or not 0 <= absorption_per_m < np.inf
            or (absorption_per_m and (gradient or not path_optic or dispersion is not None
                                      or not external_mirror))):
        raise ValueError("absorption_per_m needs nonnegative loss, external_mirror and straight single-band path_optic")
    if mirror_surface is not None:
        if not external_mirror or mirror_radius_m is not None:
            raise ValueError("mirror_surface replaces mirror_radius_m and requires external_mirror")
        for key in ("reference_m", "displaced_m"):
            mesh = np.asarray(mirror_surface[key], float)
            if (mesh.ndim != 3 or mesh.shape[1:] != (3,3) or not len(mesh)
                    or not np.isfinite(mesh).all()):
                raise ValueError("give finite mirror_surface triangles")
        if len(mirror_surface["reference_m"]) != len(mirror_surface["displaced_m"]):
            raise ValueError("mirror_surface triangle counts differ")
    if (type(mirror_absorptance) not in (int, float) or not 0 <= mirror_absorptance <= 1
            or (not external_mirror and mirror_absorptance)):
        raise ValueError("mirror_absorptance requires external_mirror and a fraction in [0,1]")
    if (type(mirror_bounces) is not int or mirror_bounces < 1
            or type(max_visits) is not int or max_visits < 1
            or (mirror_radius_m is not None and (type(mirror_radius_m) not in (float, int)
                                                 or not 0 < mirror_radius_m < np.inf))
            or (not external_mirror and (mirror_bounces != 1 or mirror_radius_m is not None
                                         or max_visits != 4096))):
        raise ValueError("external_mirror needs positive mirror_bounces, max_visits and optional mirror_radius_m")
    if type(external_mirror) is not bool or (external_mirror and transmission_plane_z_m is None):
        raise ValueError("external_mirror needs a transmission plane and a boolean")
    if (type(return_orders) is not int or return_orders < 1
            or (return_orders != 1 and return_plane_z_m is None)):
        raise ValueError("give positive return_orders with a return plane")
    if type(reflections) is not bool:
        raise ValueError("reflections must be boolean")
    origins = np.asarray(origins_m, float)
    rays = np.asarray(directions, float)
    if (not isinstance(source, str) or not source.strip() or not 0 < index < np.inf
            or not 0 < ambient_index < np.inf or origins.ndim != 2 or not len(origins)
            or origins.shape[1] != 3 or origins.shape != rays.shape
            or not np.isfinite(origins).all() or not np.isfinite(rays).all()
            or min(rays[:, 2]) <= 0):
        raise ValueError("provide source, positive indices and paired xyz origins and +z directions")
    if return_plane_z_m is not None and (
            not reflections or type(return_plane_z_m) not in (int, float)
            or not np.isfinite(return_plane_z_m) or return_plane_z_m > min(origins[:, 2])):
        raise ValueError("return_plane_z_m requires reflections and a plane at or below all launches")
    if transmission_plane_z_m is not None and (
            return_plane_z_m is None or type(transmission_plane_z_m) not in (int, float)
            or not np.isfinite(transmission_plane_z_m)):
        raise ValueError("transmission_plane_z_m requires a finite plane and a return plane")
    rays = rays/np.linalg.norm(rays, axis=1)[:, None]
    counts = Counter(tuple(sorted(f)) for cell in case["tetrahedra"] for f in combinations(cell, 3))
    clear = {tuple(sorted(f)): name for name, row in surfaces.items() for f in row["triangles"]}
    x = np.asarray(case["nodes_m"])
    d = np.asarray(motion["displacement_m"])
    mids = {tuple(sorted(e)): len(x)+i for i,e in enumerate(motion.get("mid_edges", []))}
    if mids:
        x = np.vstack((x, x[motion["mid_edges"]].mean(axis=1)))
        d = np.vstack((d, motion["mid_displacement_m"]))
    if type(gradient) is not bool or (gradient and path_optic is None):
        raise ValueError("gradient needs path_optic")
    if type(quadratic) is not bool or (quadratic and not gradient):
        raise ValueError("quadratic requires gradient")
    if path_optic is not None:
        required = {"wavelength_m", "coefficient_per_Pa", "max_difference_Pa"}
        if ((mids and not quadratic) or set(path_optic)-{"dn_per_K"} != required
                or not all(type(v) in (float, int) and np.isfinite(v) for v in path_optic.values())
                or min(path_optic["wavelength_m"], path_optic["max_difference_Pa"]) <= 0):
            raise ValueError("path_optic needs linear tetrahedra or quadratic gradient and finite optical coefficients")
    faces, labels = [], []
    for face, count in counts.items():
        if count != 1:
            continue
        if mids and not quadratic:
            a,b,c = face
            ab,ac,bc = [mids[e] for e in combinations(face,2)]
            faces.extend([(a,ab,ac),(b,ab,bc),(c,ac,bc),(ab,ac,bc)])
        else:
            faces.append(face)
        labels.extend([clear.get(face, "opaque")]*(4 if mids and not quadratic else 1))
    epsilon = np.linalg.norm(np.ptp(x,axis=0))*1e-11

    def trace(nodes, displaced=False, reverse=None):
        starts, axes = (origins, rays) if reverse is None else reverse
        entry_side, exit_side = ("back", "front") if reverse is None else ("front", "back")
        near, far = return_plane_z_m, transmission_plane_z_m
        if reverse is not None:
            near, far = far, near
        triangles = nodes[np.asarray(faces)]
        if max(origins[:,2]) >= min(nodes[:,2]):
            raise ValueError("launch upstream below the entire lens")
        obstacles = []
        for name, cells in case.get("blocks", {}).items():
            skin = Counter(tuple(sorted(f)) for cell in cells
                           for f in combinations(cell,3))
            exterior = [f for f,count in skin.items() if count == 1]
            assembly = motion["assembly_deformed_m"] if displaced else case["assembly_nodes_m"]
            triangles_block = np.asarray(assembly)[np.asarray(exterior)]
            if max(origins[:,2]) >= triangles_block[:,:,2].min():
                raise ValueError(f"launch upstream of the {name} base")
            if external_mirror and transmission_plane_z_m <= triangles_block[:,:,2].max():
                raise ValueError(f"place the external mirror beyond the {name}")
            obstacles.append((name, exterior, triangles_block))
        medium = None
        if displaced and gradient:
            from ._lens_gradient import Medium
            medium = Medium(case, motion, nodes[:len(case["nodes_m"])], index, faces, path_optic, quadratic)
        if transmission_plane_z_m is not None and transmission_plane_z_m <= max(nodes[:,2]):
            raise ValueError("transmission_plane_z_m must be beyond the lens")

        panel = None
        if mirror_surface is not None:
            panel = np.asarray(mirror_surface["displaced_m" if displaced else "reference_m"], float)
            if panel[:,:,2].min() <= max([max(nodes[:,2])] + [b[:,:,2].max() for _,_,b in obstacles]):
                raise ValueError("place mirror_surface beyond the lens assembly")

        def returned(start, incoming, field, launch, entry_length, inside, downstream=False):
            # Power operators exclude the common scalar OPL phase.
            plane = far if downstream else near
            if (plane-start[2])*incoming[2] <= 0:
                return dict(status="away")
            distance = (plane-start[2])/incoming[2]
            surface = {}
            if panel is not None and downstream == (reverse is None):
                target = _first(panel, start, incoming, epsilon)
                if target is not None:
                    i, _, point, normal, normals = target
                    if np.max(np.linalg.norm(np.cross(normals, normal), axis=1)) > 1e-9:
                        raise ValueError("ambiguous mirror_surface edge normal")
                    distance = (point-start) @ incoming
                    a,b,c = panel[i]
                    u,v = np.linalg.lstsq(np.stack([b-a,c-a], axis=1), point-a, rcond=None)[0]
                    weights = np.maximum([1-u-v,u,v], 0.)
                    surface["mirror_hit"] = dict(triangle=i, normal=normal.tolist(),
                                                 weights=(weights/weights.sum()).tolist())
            stop = None
            for name, _, block in obstacles:
                candidate = _first(block, start, incoming, epsilon)
                if candidate is not None:
                    t = (candidate[2]-start) @ incoming
                    if t <= distance:
                        distance, stop = t, name
            return dict(status="blocked_"+stop if stop else ("transmitted" if downstream else "returned"),
                        point_m=(start+distance*incoming).tolist(), direction=incoming.tolist(),
                        optical_path_m=float(inside+ambient_index*(entry_length+distance)),
                        **({} if stop else surface), **_response(field, launch))

        def ghosts(front, reflected, operator, launch, entry_length, inside, returns, transmissions):
            start = np.asarray(front["point_m"])
            facet = front["facet"]
            for leg in range(2*return_orders-int(transmissions is None)):
                # Alternate upstream and downstream exits.
                side = exit_side if leg % 2 else entry_side
                destination = transmissions if side == exit_side and transmissions is not None else returns
                report = {}
                local = index
                if medium:
                    hit, reflected, transport, path, local = medium.follow(facet, start, reflected)
                    report["path"] = path
                    operator = transport @ operator
                else:
                    hit = _first(triangles, start, reflected, epsilon)
                if hit is None:
                    failure = dict(status="unresolved")
                    destination.append(failure)
                    return
                i, ties, point, normal, normals = hit
                report.update(exit_m=point.tolist(), patch=labels[i])
                if any(labels[j] != side for j in ties):
                    failure = dict(report, status="blocked_return")
                    destination.append(failure)
                    return
                if np.max(np.linalg.norm(np.cross(normals, normal), axis=1)) > 1e-9:
                    failure = dict(report, status="edge_return")
                    destination.append(failure)
                    return
                if not medium and displaced and path_optic is not None:
                    pair = [dict(point_m=start, direction=reflected), dict(point_m=point)]
                    transport, report["path"] = _path(case, motion, nodes, pair, index,
                                                      absorption_per_m=absorption_per_m, **path_optic)
                    if absorption_per_m:
                        deposit(operator, report["path"])
                    operator = transport @ operator
                if absorption_per_m and not displaced:
                    operator = np.exp(-absorption_per_m*np.linalg.norm(point-start)/2)*operator
                inside += (report["path"]["optical_path_m"] if "path" in report
                           else index*np.linalg.norm(point-start))
                ratio = local/ambient_index
                if side == entry_side or transmissions is not None:
                    outgoing = _bend(reflected, normal, ratio)
                    if outgoing is None:
                        report["status"] = "critical_or_reflected_"+side
                        if side == entry_side:
                            report["status"] = "critical_or_reflected_return"
                    else:
                        field = _fresnel(reflected, outgoing, normal, ratio) @ operator
                        report.update(returned(point, outgoing, field, launch, entry_length,
                                               inside, side == exit_side))
                    destination.append(report)
                reflected, mirror = _reflect(reflected, normal, ratio)
                operator = mirror @ operator
                start, facet = point, faces[i]

        def deposit(operator, path):
            losses.append(dict(nodes=path["nodes"], absorbed_fraction=path["absorbed_fraction"],
                               **_response(operator, launch)))

        results = []
        for origin, ray in zip(starts, axes):
            launch = ray
            transmission = []
            interior = np.eye(3)
            hits = []
            result = dict(hits=hits, status="transmitted")
            if absorption_per_m and displaced:
                losses = result["losses"] = []
            for side, ratio in ((entry_side,ambient_index/index), (exit_side,index/ambient_index)):
                if medium and hits:
                    hit, ray, interior, report, local = medium.follow(hits[0]["facet"], origin, ray)
                    result["path"] = report
                    ratio = local/ambient_index
                elif medium and quadratic:
                    hit = medium.quadratic.first(origin, ray, epsilon)
                else:
                    hit = _first(triangles, origin, ray, epsilon)
                if obstacles and not hits:
                    first = None
                    for name, exterior, block in obstacles:
                        stop = _first(block, origin, ray, epsilon)
                        if stop and (hit is None or (stop[2]-hit[2]) @ ray <= epsilon):
                            hit = stop
                            first = name, exterior[stop[0]]
                    if first:
                        name, facet = first
                        result["status"] = "blocked_"+name
                        hits.append(dict(point_m=hit[2].tolist(), patch=name,
                                         facet=facet, normal=hit[3].tolist()))
                        break
                if hit is None:
                    result["status"] = "miss" if not hits else "unresolved"
                    break
                i, ties, origin, normal, normals = hit
                hits.append(dict(point_m=origin.tolist(), patch=labels[i], facet=faces[i],
                                 normal=normal.tolist()))
                if any(labels[j] != side for j in ties):
                    result["status"] = "blocked_"+side
                    break
                if np.max(np.linalg.norm(np.cross(normals, normal), axis=1)) > 1e-9:
                    result["status"] = "edge_"+side
                    break
                if medium:
                    if side == entry_side:
                        local = medium.entry(faces[i], origin)
                        ratio = ambient_index/local
                    hits[-1].update(index=local, incoming=ray.tolist())
                incoming = ray
                outgoing = _bend(incoming, normal, ratio)
                if (side == exit_side and displaced and not medium and path_optic is not None
                        and (reflections or outgoing is not None)):
                    interior, result["path"] = _path(case, motion, nodes, hits, index,
                                                     absorption_per_m=absorption_per_m, **path_optic)
                    if absorption_per_m:
                        deposit(transmission[0], result["path"])
                if absorption_per_m and side == exit_side and not displaced:
                    interior *= np.exp(-absorption_per_m*np.linalg.norm(origin-hits[0]["point_m"])/2)
                if reflections:
                    reflected, operator = _reflect(ray, normal, ratio)
                    if side == exit_side:
                        operator = operator @ interior @ transmission[0]
                    hits[-1]["reflection"] = dict(direction=reflected.tolist(),
                                                  **_response(operator, launch))
                    if return_plane_z_m is not None:
                        if side == entry_side:
                            entry_length = np.linalg.norm(origin-starts[len(results)])
                            result["returns"] = [returned(origin, reflected, operator, launch,
                                                          entry_length, 0.)]
                        else:
                            forward = (result["path"]["optical_path_m"] if "path" in result else
                                       index*np.linalg.norm(origin-hits[0]["point_m"]))
                            transmissions = None
                            if transmission_plane_z_m is not None:
                                direct = dict(exit_m=origin.tolist(), patch=side)
                                if outgoing is None:
                                    direct["status"] = "critical_or_reflected_"+exit_side
                                else:
                                    field = _fresnel(ray, outgoing, normal, ratio) @ interior @ transmission[0]
                                    direct.update(returned(origin, outgoing, field, launch,
                                                           entry_length, forward, True))
                                transmissions = result["transmissions"] = [direct]
                            ghosts(hits[-1], reflected, operator, launch, entry_length,
                                   forward, result["returns"], transmissions)
                ray = outgoing
                if ray is None:
                    result["status"] = "critical_or_reflected_"+side
                    break
                transmission.append(_fresnel(incoming, ray, normal, ratio))
                hits[-1]["direction"] = ray.tolist()
            if "path" in result:
                result["internal_path_m"] = sum(s["length_m"] for s in result["path"]["segments"])
            elif len(hits) == 2:
                result["internal_path_m"] = float(np.linalg.norm(
                    np.subtract(hits[1]["point_m"], hits[0]["point_m"])))
            if result["status"] == "transmitted":
                operator = transmission[1] @ interior @ transmission[0]
                result["transmission"] = _response(operator, launch)
            results.append(result)
        if external_mirror and reverse is None:
            def reflection(beam):
                normal = np.asarray(beam.get("mirror_hit", {}).get("normal", [0.,0.,1.]))
                return np.eye(3)-2*np.outer(normal, normal)

            for launch, result in zip(rays, results):
                visits = result["reentries"] = []

                def enqueue(records, status, prefix):
                    for j, beam in enumerate(records):
                        if beam["status"] != status:
                            continue
                        if ((panel is not None and "mirror_hit" not in beam)
                                or (mirror_radius_m is not None
                                    and np.linalg.norm(beam["point_m"][:2]) > mirror_radius_m)):
                            beam["mirror_action"] = "escaped"
                        elif mirror_absorptance == 1:
                            beam["mirror_action"] = "absorbed"
                        elif len(prefix) >= mirror_bounces:
                            beam["mirror_action"] = "truncated"
                        else:
                            if len(paths)+scheduled >= max_visits:
                                raise ValueError("mirror tree exceeds max_visits per launch")
                            beam["mirror_action"] = "reflected"
                            paths.append((prefix+[j], beam))

                paths = []
                scheduled = 0
                enqueue(result.get("transmissions", []), "transmitted", [])
                while paths:
                    generation, paths = paths, []
                    scheduled += len(generation)
                    points = np.array([beam["point_m"] for _, beam in generation])
                    reflected = np.array([reflection(beam) @ beam["direction"] for _, beam in generation])
                    if np.any(reflected[:,2] >= 0):
                        raise ValueError("mirror_surface reflections must point upstream")
                    backward = trace(nodes, displaced, (points, reflected))
                    for (orders, beam), direction, back in zip(generation, reflected, backward):
                        incident = np.asarray(beam["real"])+1j*np.asarray(beam["imag"])
                        mirror = -np.sqrt(1-mirror_absorptance)*reflection(beam) @ incident
                        visit = dict(transmission_index=orders[0], orders=orders, direction=direction.tolist(),
                                     point_m=beam["point_m"], optical_path_m=beam["optical_path_m"],
                                     status=back["status"], hits=back["hits"], **_response(mirror, launch))
                        if "losses" in back:
                            visit["losses"] = back["losses"]
                            for loss in visit["losses"]:
                                field = np.asarray(loss["real"])+1j*np.asarray(loss["imag"])
                                loss.update(_response(field @ mirror, launch))
                        if "path" in back:
                            visit["path"] = back["path"]
                        # Plane operators and OPL refer to the original launch.
                        # Local interface hits retain their basis.
                        for key, target in (("transmissions","upstream"), ("returns","downstream")):
                            visit[target] = back.get(key, [])
                            for record in visit[target]:
                                if "real" in record:
                                    field = np.asarray(record["real"])+1j*np.asarray(record["imag"])
                                    record.update(_response(field @ mirror, launch))
                                    record["optical_path_m"] += beam["optical_path_m"]
                        visits.append(visit)
                        enqueue(visit["downstream"], "returned", orders)
        return results

    report = dict(source=source, frame=case["frame"], index=index, ambient_index=ambient_index,
                origins_m=origins.tolist(), directions=rays.tolist(), facets=len(faces),
                reference=trace(x), displaced=trace(x+d, True))
    if absorption_per_m:
        report.update(absorption_per_m=absorption_per_m, lens_nodes=len(case["nodes_m"]))
    if external_mirror:
        report.update(external_mirror=True, mirror_bounces=mirror_bounces,
                      mirror_absorptance=mirror_absorptance,
                      mirror_radius_m=mirror_radius_m, max_visits=max_visits)
    if path_optic is not None:
        report["wavelength_m"] = path_optic["wavelength_m"]
    if dispersion is not None:
        if not path_optic or not isinstance(dispersion, list) or not dispersion:
            raise ValueError("dispersion requires path_optic and additional spectral rows")
        seen = {path_optic["wavelength_m"]}
        report["spectrum"] = []
        for row in dispersion:
            keys = {"wavelength_m", "index", "ambient_index", "dn_per_K", "coefficient_per_Pa"}
            if (not isinstance(row, dict) or set(row) != keys
                    or any(type(v) not in (int, float) or not np.isfinite(v) for v in row.values())
                    or row["wavelength_m"] in seen):
                raise ValueError("give distinct dispersion wavelengths and finite index and material data")
            seen.add(row["wavelength_m"])
            law = {k: row[k] for k in ("wavelength_m", "dn_per_K", "coefficient_per_Pa")}
            report["spectrum"].append(evaluate(
                case, motion, surfaces, source=source, origins_m=origins, directions=rays,
                index=row["index"], ambient_index=row["ambient_index"], path_optic=dict(path_optic, **law),
                gradient=gradient, quadratic=quadratic, reflections=reflections,
                return_plane_z_m=return_plane_z_m, return_orders=return_orders,
                transmission_plane_z_m=transmission_plane_z_m, external_mirror=external_mirror,
                mirror_bounces=mirror_bounces, mirror_radius_m=mirror_radius_m, max_visits=max_visits,
                mirror_absorptance=mirror_absorptance, mirror_surface=mirror_surface))
    return report
