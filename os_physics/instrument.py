"""Register planar and tessellated Mech faces and solve for heating by fixed laboratory rays."""
from importlib.metadata import version
import hashlib
import json

import numpy as np

from . import overlap, solve as model
from ._instrument import sample
from ._tag_pose import observe
from .ray_monitor import _hit
from .transfer import _power, _xyz


def facets(packet, pick, frame):
    """Reference P1 trace on an oriented Mech tessellation, welding periodic seams."""
    from scipy.spatial import cKDTree

    if (pick.get("observation_id")!=packet.get("observation_id") or pick.get("status")!="ok"
            or packet.get("units")!="mm" or packet.get("coordinates")!="world"
            or packet.get("winding")!="ccw_outward"):
        raise ValueError("require a matching world Mech pick")
    items = [x for x in packet["instances"] if x["id"]==pick["instance"]]
    if len(items)!=1:
        raise ValueError("ambiguous or missing instance")
    item = items[0]
    face = pick["face"]
    ids = np.flatnonzero(np.asarray(item["triangle_faces"])==face)
    if pick["triangle"] not in ids:
        raise ValueError("pick triangle outside face")
    tri = np.asarray(item["triangles"])[ids]
    vertices = np.unique(tri)
    x = _xyz(item["vertices_mm"],"Mech vertices")[vertices]/1000
    # Only merge roundoff-level duplicates. Refuse transitive near-neighbour chains.
    groups = cKDTree(x).query_ball_tree(cKDTree(x),1e-14)
    roots = np.array([min(g) for g in groups])
    if any(set(g)!=set(groups[r]) for g,r in zip(groups,roots)):
        raise ValueError("ambiguous seam")
    keep,indices = np.unique(roots,return_inverse=True)
    triangles = indices.ravel()[np.searchsorted(vertices,tri)]
    if (any(len(set(t))!=3 for t in triangles)
            or len(np.unique(np.sort(triangles,axis=1),axis=0))!=len(triangles)):
        raise ValueError("degenerate or repeated facet")
    return dict(frame=frame,face=[item["id"],face],points_m=x[keep].tolist(),
                nodes=vertices[keep].tolist(),triangles=triangles.tolist(),
                cad_facets=dict(observation_id=packet["observation_id"],instance=item["id"],
                                face=face,triangles=ids.tolist(),merged=len(x)-len(keep)))


def heated_facets(packet, pick, *, mesh, thermal, mechanical, tolerance_m=1e-10, thermal_split=None):
    """Solve a shared P2 thermal / P1 elastic mesh and verify the complete CAD skin."""
    from collections import Counter
    from itertools import combinations
    from scipy.spatial import cKDTree
    from . import quadratic_heat, solid, transfer

    if mechanical.get("order",1)!=1 or not 0<=tolerance_m<np.inf:
        raise ValueError("use linear displacement and finite nonnegative tolerance")
    obs = facets(packet,pick,mechanical["frame"])
    x = _xyz(mesh["nodes_m"],"mesh nodes")
    dist,near = cKDTree(x).query(obs["points_m"],k=2)
    ids = near[:,0]
    if (np.any(dist[:,0]>tolerance_m) or np.any(dist[:,1]<=tolerance_m)
            or len(set(ids))!=len(ids)):
        raise ValueError("require a unique solid node per welded CAD vertex")
    if thermal_split is None:
        heat = quadratic_heat.solve(**mesh,**thermal)
        means = heat["moments"]["cell_mean_K"]
    else:
        fine,parents = thermal_split
        heat = quadratic_heat.solve(**fine,**thermal)
        xyz = np.asarray(fine["nodes_m"])[fine["tetrahedra"]]
        volume = abs(np.linalg.det(xyz[:,1:]-xyz[:,:1]))/6
        means = (np.bincount(parents,volume*heat["moments"]["cell_mean_K"])
                 /np.bincount(parents,volume)).tolist()
        heat.update(mesh=fine,parent_cells=parents,structural_mean_K=means)
    faces = ids[obs["triangles"]]
    boundary = Counter(tuple(sorted(f)) for c in mesh["tetrahedra"] for f in combinations(c,3))
    if any(boundary[tuple(sorted(f))]!=1 for f in faces):
        raise ValueError("CAD triangles must be exposed solid faces")
    # Positive tetrahedra have outward normals pointing away from the opposite vertex.
    wanted = {tuple(sorted(f)):f for f in faces}
    for cell in np.asarray(mesh["tetrahedra"]).tolist():
        for i,node in enumerate(cell):
            face = wanted.get(tuple(sorted(cell[:i]+cell[i+1:])))
            if face is not None:
                a,b,c = x[face]
                if np.cross(b-a,c-a)@(x[node]-a)>=0:
                    raise ValueError("CAD normal points into solid")
    field = solid.solve(**mesh,**mechanical,cell_mean_K=means)
    u = np.asarray(field["displacement_m"])[ids]
    obs.update(nodes=ids.tolist(),points_m=x[ids].tolist())
    obs["history"] = [dict(time_s=heat["history"][-1]["time_s"],
        displacement_m=u.tolist(),temperature_K=np.asarray(heat["temperature_K"])[ids].tolist(),
        **transfer._pose(x[ids],u))]
    return dict(selection=dict(observation=obs,pick=pick,index=0),thermal=heat,solid=field,
                max_vertex_error_m=float(dist[:,0].max()))


def _register_facets(packet,pick,observation,tolerance_m):
    from scipy.spatial import cKDTree

    base = facets(packet,pick,observation["frame"])
    if observation["cad_facets"]!=base["cad_facets"]:
        raise ValueError("changed facet provenance")
    points = _xyz(observation["points_m"],"trace points")
    dist,idx = cKDTree(base["points_m"]).query(points,k=2)
    if (len(points)!=len(base["points_m"]) or np.any(dist[:,0]>tolerance_m)
            or np.any(dist[:,1]<=tolerance_m) or len(set(idx[:,0]))!=len(points)):
        raise ValueError("need a unique matching node per Mech vertex")
    def oriented(tri):
        return sorted(tuple(np.roll(t,-np.argmin(t))) for t in tri)
    tri = np.asarray(observation["triangles"])
    if oriented(idx[tri,0])!=oriented(base["triangles"]):
        raise ValueError("require the complete oriented Mech tessellation")
    a,b,c = points[tri].transpose(1,0,2)
    area = np.linalg.norm(np.cross(b-a,c-a),axis=1)/2
    return dict(observation_id=packet["observation_id"],versions=packet.get("versions"),
                pick=pick,face=observation["face"],frame=observation["frame"],
                area_m2=float(area.sum()),max_vertex_error_m=float(dist[:,0].max()),
                pick_projection_m=pick["distance_mm"]/1000,cad_coverage=1.,p1_coverage=1.,
                nodes=observation["nodes"],cad_facets=base["cad_facets"])


def register(packet, pick, observation, tolerance_m=1e-9):
    """Require a successful pick and the same complete oriented reference footprint."""
    if (pick.get("schema") != "os-mech/pick/1" or pick.get("status") != "ok"
            or pick.get("units") != "mm" or packet.get("units") != "mm"
            or packet.get("coordinates") != "world" or packet.get("winding") != "ccw_outward"
            or not packet.get("observation_id") or pick.get("observation_id") != packet["observation_id"]):
        raise ValueError("use a successful Mech pick from this observation in mm")
    frame = observation["frame"]
    selection = sample(frame, packet, pick["instance"], pick["face"], observation, 0, tolerance_m)
    item = next(i for i in packet["instances"] if i["id"] == pick["instance"])
    tri = pick["triangle"]
    if (type(tri) is not int or not 0 <= tri < len(item["triangles"])
            or item["triangle_faces"][tri] != pick["face"]):
        raise ValueError("pick triangle must belong to the selected face")
    if not selection["render"]:
        raise ValueError("incomplete Mech vertex coverage on the tagged P1 face")
    if "cad_facets" in observation:
        return _register_facets(packet,pick,observation,tolerance_m)
    vertices = np.asarray(item["vertices_mm"])[selection["vertex_indices"]]/1000
    triangles = selection["render"]["objects"][0]["triangles"]
    check = overlap.solve(frame, dict(nodes_m=vertices, triangles=triangles),
                          dict(nodes_m=observation["points_m"],
                               triangles=np.asarray(observation["triangles"])[:, ::-1]),
                          tolerance_m=tolerance_m)
    return dict(observation_id=packet["observation_id"], versions=packet.get("versions"),
                pick=pick, face=observation["face"], frame=frame,
                area_m2=check["area_m2"], plane_error_m=check["plane_error_m"],
                cad_coverage=check["a"]["covered_fraction"], p1_coverage=check["b"]["covered_fraction"],
                normal=check["normal_a"], nodes=observation["nodes"])


def _native(local, row, faces, origins, directions):
    try:
        from os_optics.config import NumericalConfig
    except ImportError as exc:
        raise ValueError("install compatible OS Optics or select physics") from exc
    from os_optics.math.pose import Pose
    from os_optics.math.vectors import reflect
    from os_optics.optics.surfaces.geometry import intersect
    from os_optics.scene.model import ApertureG, InteractionG, SurfaceG

    pose = Pose(np.asarray(row["rotation"]), 1000*np.asarray(row["translation_m"]))
    world = pose.apply_points(local*1000)
    cfg = NumericalConfig()
    best = np.full(len(origins), np.inf)
    found = [None]*len(origins)
    for i, (a, b, c) in enumerate(world[faces]):
        u = (b-a)/np.linalg.norm(b-a)
        n = np.cross(u, c-a)
        n /= np.linalg.norm(n)
        v = np.cross(n, u)
        corners = tuple((float(p @ u), float(p @ v)) for p in (a-a, b-a, c-a))
        aperture = ApertureG(shape="polygon", vertices=corners)
        mirror = SurfaceG(str(i), "optic", "plane", a, n, u, v, a, 0., n,
                          aperture, 0., "air", "air", InteractionG("mirror"))
        hits = intersect(mirror, 1000*origins, directions, cfg)
        for j in np.flatnonzero(hits.inside & (hits.t < best)):
            best[j] = hits.t[j]
            found[j] = (i, hits.point[j]/1000, reflect(directions[j], n))
    return found


def _standalone(world, faces, origins, directions):
    for origin, d in zip(origins, directions):
        hit = _hit(world, world, faces, origin, d, np.eye(3)[:2])
        if hit["status"] != "hit":
            yield None
            continue
        i = hit["triangle"]
        a, b, c = world[faces[i]]
        n = np.cross(b-a, c-a)
        n /= np.linalg.norm(n)
        yield i, np.asarray(hit["point_m"]), d-2*(n @ d)*n


def trace(observation, index, origins_m, directions, power_W, absorptance, *,
          backend="physics", tolerance_m=1e-9):
    """Trace one opaque P1 surface. A miss leaves the laboratory beam unabsorbed."""
    if type(index) is not int or not 0 <= index < len(observation["history"]):
        raise ValueError("select a valid observation history index")
    row = observation["history"][index]
    points = np.asarray(observation["points_m"])
    moved = points + row["displacement_m"]
    faces = np.asarray(observation["triangles"])
    origins = _xyz(origins_m, "origins_m")
    rays = _xyz(directions, "directions")
    watts = np.asarray(power_W, float)
    if (origins.shape != rays.shape or watts.shape != (len(rays),) or not np.isfinite(watts).all()
            or (watts < 0).any() or not np.isfinite(watts.sum())
            or not np.allclose(np.linalg.norm(rays, axis=1), 1., atol=1e-10, rtol=0)
            or type(absorptance) not in (float, int) or not 0 <= absorptance <= 1):
        raise ValueError("give unit rays, nonnegative incident watts and absorptance in [0,1]")
    if backend == "optics":
        pose_keys = {"rotation", "translation_m", "residual_m"}
        if not pose_keys.intersection(row):
            # Displacement-only observation: the world coordinates already contain all motion.
            pose = dict(rotation=np.eye(3), translation_m=np.zeros(3))
            candidates = _native(moved, pose, faces, origins, rays)
        elif pose_keys <= row.keys():
            candidates = _native(points+row["residual_m"], row, faces, origins, rays)
        else:
            raise ValueError("provide the complete pose and residual_m or displacement_m alone")
    elif backend == "physics":
        candidates = _standalone(moved, faces, origins, rays)
    else:
        raise ValueError("choose physics or optics")
    hits, missed = [], []
    for j, hit in enumerate(candidates):
        if hit is None:
            missed.append(j)
            continue
        i, x, reflected = hit
        hits.append(dict(ray=j, triangle=i, point_m=x.tolist(), reflected_direction=reflected.tolist(),
                         absorbed_W=float(watts[j]*absorptance), reflected_W=float(watts[j]*(1-absorptance))))
    absorbed = [h["absorbed_W"] for h in hits]
    if hits:
        heat = _power([h["point_m"] for h in hits], absorbed, sum(absorbed), moved, faces, tolerance_m)
        if heat["uncovered_indices"]:
            raise ValueError(f"uncovered return hits {heat['uncovered_indices']}")
    else:
        heat = dict(nodal_power_W=[0.]*len(points), mapped_W=0., unmapped_W=0.,
                    uncovered_indices=[], balance_error_W=0.)
    escaped = float(watts[missed].sum())
    reflected = sum(h["reflected_W"] for h in hits)
    return dict(index=index, time_s=row["time_s"], hits=hits, missed=missed,
                incident_W=float(watts.sum()), missed_W=escaped, reflected_W=reflected,
                return_heat=heat, balance_error_W=float(watts.sum()-escaped-reflected-heat["mapped_W"]))


def trace_path(observations, observation, index, bundle, path, *, scene=None, backend="physics",
               tolerance_m=1e-9, volume=None):
    """Trace sequential or nearest-hit mirror paths with a black detector."""
    if not isinstance(path, list) or not path:
        raise ValueError("end path with a detector")
    names = [observation]
    for k, item in enumerate(path):
        key = "responsivity_A_W" if k == len(path)-1 else "absorptance"
        if (not isinstance(item, dict) or set(item) != {"observation", key}
                or not isinstance(item["observation"], str) or item["observation"] not in observations
                or type(item[key]) not in (int, float) or not 0 <= item[key] < np.inf
                or (key == "absorptance" and item[key] > 1)):
            raise ValueError(f"path needs a named observation and valid {key}")
        name = item["observation"]
        if observations[name]["face"] == observations[names[-1]]["face"]:
            raise ValueError("separate consecutive path surfaces")
        names.append(name)

    if scene is not None:
        from ._instrument_scene import scene_trace
        if not 0 < tolerance_m < np.inf:
            raise ValueError("use positive finite scene tolerance_m")
        return scene_trace(observations, index, names, bundle, path, scene, backend, tolerance_m, volume)

    current = bundle
    ids = list(range(len(bundle["power_W"])))
    hops = []
    missed = absorbed = detected = 0.
    centroid = None
    for k, name in enumerate(names):
        face = observations[name]
        hop = trace(face, index, **current, backend=backend, tolerance_m=tolerance_m)
        if hops and (face["frame"] != observations[observation]["frame"]
                     or hop["time_s"] != hops[0]["time_s"]):
            raise ValueError("align optical path frames and times")
        hop.update(observation=name, nodes=face["nodes"], missed=[ids[i] for i in hop["missed"]])
        hops.append(hop)
        missed += hop["missed_W"]
        for hit in hop["hits"]:
            hit["ray"] = ids[hit["ray"]]
        power = hop["return_heat"]["mapped_W"]
        if k == len(path):
            detected = power
            if detected:
                centroid = np.average([h["point_m"] for h in hop["hits"]], axis=0,
                                      weights=[h["absorbed_W"] for h in hop["hits"]]).tolist()
            break
        absorbed += power
        reflected = [h for h in hop["hits"] if h["reflected_W"] > 0]
        if not reflected:
            break
        ids = [h["ray"] for h in reflected]
        current = dict(origins_m=[h["point_m"] for h in reflected],
                       directions=[h["reflected_direction"] for h in reflected],
                       power_W=[h["reflected_W"] for h in reflected],
                       absorptance=path[k].get("absorptance", 1.))
    incident = hops[0]["incident_W"]
    return dict(index=index, time_s=hops[0]["time_s"], hops=hops, incident_W=incident,
                missed_W=missed, mirror_absorbed_W=absorbed, detected_W=detected,
                current_A=detected*path[-1]["responsivity_A_W"], centroid_m=centroid,
                balance_error_W=incident-missed-absorbed-detected)


class _Paused(Exception):
    """A completed outer iteration is available for later continuation."""


def _digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, allow_nan=False,
                                     separators=(",", ":")).encode()).hexdigest()


class _Progress:
    def __init__(self, job, iterations, checkpoint):
        self.job = job
        self.iterations = iterations
        self.checkpoint = checkpoint

    def start(self, case, baseline):
        # Include compiled node order even when reordered JSON keys compare equal.
        self.key = _digest([self.job, case])
        if self.checkpoint is None:
            return [], np.zeros_like(baseline)
        state = dict(self.checkpoint)
        checksum = state.pop("checksum", None)
        if (checksum != _digest(state) or state.get("schema") != "instrument/1"
                or state.get("input") != self.key):
            raise ValueError("damaged or mismatched instrument checkpoint")
        return list(state["residuals_W"]), np.array(state["next_power_W"], float)

    def pause(self, residuals, target):
        state = dict(schema="instrument/1", input=self.key,
                     residuals_W=residuals, next_power_W=target.tolist())
        raise _Paused(dict(state, checksum=_digest(state)))


def advance(job, iterations, checkpoint=None):
    """Run up to iterations more full contact solves from a JSON import_contact job."""
    from . import import_contact
    if type(iterations) is not int or iterations < 1 or not isinstance(job.get("instrument"), dict):
        raise ValueError("give an instrument job and positive integer iterations")
    progress = _Progress(job, iterations, checkpoint)
    try:
        fields = import_contact.solve(**dict(job, instrument=dict(job["instrument"], _progress=progress)))
    except _Paused as pause:
        return dict(status="paused", checkpoint=pause.args[0])
    return dict(status="converged", fields=fields)


def couple(case, surfaces, observations, *, packet, pick, observation, source, frame,
           schedule, tolerance_W, max_iterations=20, tolerance_m=1e-9, backend="physics", path=None, scene=None,
           _progress=None):
    """Re-solve the complete contact path from the same initial state after each update."""
    if (frame != case["structure"]["frame"] or not isinstance(source, str) or not source.strip()
            or observation not in (observations or {}) or "times_s" not in case.get("thermal", {})
            or not isinstance(schedule, list) or len(schedule) != len(case["steps"]) or not any(schedule)):
        raise ValueError("give registered frame, source, observation and one ray bundle or null per interval")
    if (type(max_iterations) is not int or max_iterations < 2 or type(tolerance_W) not in (float, int)
            or not 0 < tolerance_W < np.inf):
        raise ValueError("use at least two solves and positive finite tolerance_W")
    if scene is not None and path is None:
        raise ValueError("scene requires an instrument path")
    xyz = np.asarray(case["structure"]["nodes_m"])
    baseline = np.array([s.get("extra_power_W", np.zeros(len(xyz))) for s in case["steps"]], float)
    applied = np.zeros_like(baseline)
    dt = np.diff(case["thermal"]["times_s"])
    residuals = []
    if _progress is not None:
        if not isinstance(_progress, _Progress):
            raise ValueError("use instrument.advance for checkpoints")
        residuals, applied = _progress.start(case, baseline)
    start = len(residuals)
    for iteration in range(start, max_iterations):
        for step, power in zip(case["steps"], baseline+applied):
            step["extra_power_W"] = power.tolist()
        result = model(case)
        fields = observe(xyz, surfaces, result, observations if path is not None
                         else {observation: observations[observation]})
        optic = fields[observation]
        if iteration == start:
            registration = register(packet, pick, optic, tolerance_m)
        target = np.zeros_like(applied)
        records = []
        for i, bundle in enumerate(schedule):
            if bundle is None:
                continue
            if path is None:
                audit = trace(optic, i, **bundle, backend=backend, tolerance_m=tolerance_m)
                nodes = optic["nodes"]
                target[i, nodes] = audit["return_heat"]["nodal_power_W"]
            else:
                volume = None
                if scene is not None and "bulk" in scene:
                    cells = case["structure"]["tetrahedra"]
                    names = [None]*len(cells)
                    for name, report in case["metadata"]["bodies"].items():
                        offset = report["cell_offset"]
                        count = len(report["cell_regions"])
                        names[offset:offset+count] = [name]*count
                    moved = xyz+result["history"][i]["structure"]["displacement_m"]
                    volume = dict(frame=frame, tetrahedra=cells, nodes_m=moved, cell_bodies=names,
                                  reference_nodes_m=xyz,
                                  temperature_K=result["history"][i]["temperature_K"])
                audit = trace_path(fields, observation, i, bundle, path, scene=scene, volume=volume,
                                   backend=backend, tolerance_m=tolerance_m)
                if volume is not None:
                    target[i] += audit["bulk_nodal_W"]
                for hop in audit["hops"]:
                    target[i, hop["nodes"]] += hop["return_heat"]["nodal_power_W"]
                nodes = slice(None)
                audit["charge_C"] = float(audit["current_A"]*dt[i])
            audit.update(applied_W=float(applied[i].sum()), applied_J=float(dt[i]*applied[i].sum()),
                         applied_nodal_W=applied[i, nodes].tolist())
            records.append(audit)
        residuals.append(float(np.abs(applied-target).sum(axis=1).max()))
        if iteration and residuals[-1] <= tolerance_W:
            integrated = {}
            if path is not None:
                integrated.update(path=path, charge_C=sum(r["charge_C"] for r in records))
                if scene is not None:
                    integrated["scene"] = scene
                    if "bulk" in scene:
                        integrated["bulk_absorbed_J"] = sum(
                            float(dt[r["index"]])*r["bulk_absorbed_W"] for r in records)
                    for key in ("blocked", "transmitted"):
                        integrated[key+"_J"] = sum(float(dt[r["index"]])*r[key+"_W"] for r in records)
                for key in ("incident", "missed", "mirror_absorbed", "detected", "balance_error"):
                    integrated[key+"_J"] = sum(float(dt[r["index"]])*r[key+"_W"] for r in records)
            return result, dict(source=source, registration=registration, backend=backend, **integrated,
                                optics_version=version("os-optics") if backend == "optics" else None,
                                stages=records, residuals_W=residuals, tolerance_W=tolerance_W,
                                applied_J=sum(r["applied_J"] for r in records))
        if (_progress is not None and len(residuals)-start == _progress.iterations
                and len(residuals) < max_iterations):
            _progress.pause(residuals, target)
        applied = target
    raise ValueError(f"instrument coupling unresolved after {max_iterations} solves: {residuals[-1]} W")


def filmports(observation, s, p, *, source, temperature_K, angle_tolerance_deg=1e-7):
    """Build both incidence laws from matched Photonics power-wave matrices."""
    if (not isinstance(observation, str) or not observation.strip()
            or not isinstance(source, str) or not source.strip()
            or type(angle_tolerance_deg) not in (float, int) or not 0 <= angle_tolerance_deg < 90):
        raise ValueError("give observation, source and nonnegative angle tolerance")
    temperatures = np.asarray(temperature_K, float)
    if (temperatures.shape != (2,) or not np.isfinite(temperatures).all()
            or not 0 < temperatures[0] < temperatures[1]):
        raise ValueError("give the validated temperature_K interval")
    shared = None
    ports = [{}, {}]
    for pol, packet in (("s", s), ("p", p)):
        request = dict(packet["input"])
        result = packet["result"]
        if (request.get("task") != "filmports" or request.pop("polarization", None) != pol
                or result.get("basis") != "tangential-"+pol):
            raise ValueError("expected tangential s and p filmports packets")
        request.pop("incident", None)
        if shared is not None and request != shared:
            raise ValueError("use the same filmports stack, wavelength and angle")
        if result["reference_planes_nm"] != s["result"]["reference_planes_nm"]:
            raise ValueError("use common reference planes")
        shared = request
        left = request.get("incident_n", 1.)
        right = request["substrate_n"]
        angle = request.get("angle_deg", 0.)
        if (any(type(v) not in (float, int) or not 0 < v < np.inf
                for v in (left, right, request["wavelength_nm"]))
                or not 0 <= angle < 90):
            raise ValueError("give real positive indices and propagating incidence")
        kx = left*np.sin(np.deg2rad(angle))
        if kx >= right:
            raise ValueError("need two propagating ports")
        rear = float(np.rad2deg(np.arcsin(kx/right)))
        if not np.allclose([result["kx_over_k0"], result["rear_angle_deg"]], [kx, rear],
                           atol=1e-10, rtol=1e-10):
            raise ValueError("inconsistent reverse angle or tangential momentum")
        raw = np.asarray(result["S"], float)
        if raw.shape != (2, 2, 2) or not np.isfinite(raw).all():
            raise ValueError("need complex 2 by 2 port matrix")
        matrix = raw[..., 0]+1j*raw[..., 1]
        if (np.linalg.norm(matrix, 2) > 1+1e-10
                or abs(matrix[0, 1]-matrix[1, 0]) > 1e-10):
            raise ValueError("expected passive reciprocal filmports")
        for j, channels in enumerate(ports):
            r, t = matrix[j, j], matrix[1-j, j]
            tau = min(1., float(abs(t)**2))
            alpha = max(0., 1-tau-float(abs(r)**2))
            channels[pol] = dict(absorptance=[alpha]*2, transmittance=[tau]*2,
                                 r_phase_rad=float(np.angle(r)), t_phase_rad=float(np.angle(t)))

    def law(j, n, substrate, incidence):
        return {observation: dict(model="table", source=source, temperature_K=temperatures.tolist(),
                                  wavelength_nm=request["wavelength_nm"], incident_n=n,
                                  substrate_n=substrate, reenter=True, channels=ports[j],
                                  port_angle_deg=incidence, angle_tolerance_deg=angle_tolerance_deg,
                                  reference_planes_nm=s["result"]["reference_planes_nm"])}

    return dict(coatings=law(0, left, right, angle), back_coatings=law(1, right, left, rear))


def filmports_grid(observation, packets, *, source, temperature_K):
    """Build JSON scene laws from rows of increasing-angle (s,p) pairs, one row per K knot."""
    temperatures = np.asarray(temperature_K, float)
    if (temperatures.ndim != 1 or len(temperatures) < 2 or len(packets) != len(temperatures)
            or not np.isfinite(temperatures).all() or np.any(np.diff(temperatures) <= 0)):
        raise ValueError("provide one filmports row per increasing temperature_K knot")
    interval = temperatures[[0, -1]]
    grid = []
    planes = []
    momenta = None
    for row in packets:
        if len(row) < 2:
            raise ValueError("provide at least two angles")
        angles, values = [], []
        stack = None
        for s, p in row:
            pair = filmports(observation, s, p, source=source, temperature_K=interval)
            request = dict(s["input"])
            for key in ("angle_deg", "incident"):
                request.pop(key, None)
            front = pair["coatings"][observation]
            identity = [front[k] for k in ("incident_n", "substrate_n", "wavelength_nm")]
            if not grid and not angles:
                common = identity
            if identity != common:
                raise ValueError("keep wavelength and exterior indices fixed across the grid")
            refs = front["reference_planes_nm"]
            if stack is None:
                stack = request
                planes.append(refs)
            if stack != request or refs != planes[-1]:
                raise ValueError("use one stack and reference planes per temperature")
            angles.append(front["port_angle_deg"])
            values.append([packet["result"]["S"] for packet in (s, p)])
        if np.any(np.diff(angles) <= 0):
            raise ValueError("use increasing front angles")
        axis = (common[0]*np.sin(np.deg2rad(angles))).tolist()
        if momenta is not None and axis != momenta:
            raise ValueError("repeat the same angles at each temperature")
        momenta = axis
        grid.append(values)
    for j, side in enumerate(("coatings", "back_coatings")):
        law = pair[side][observation]
        for key in ("channels", "port_angle_deg", "angle_tolerance_deg"):
            del law[key]
        law.update(model="port_grid", temperature_K=temperatures.tolist(),
                   reference_planes_nm=planes, kx_over_k0=momenta,
                   channels={pol: [[cell[i][j][j]+cell[i][1-j][j] for cell in row]
                                   for row in grid] for i, pol in enumerate(("s", "p"))})
    return pair


def mode_overlap(profiles, area_m2):
    """Normalized scalar field Gram matrix on common transverse quadrature points."""
    p, area = np.asarray(profiles, float), np.asarray(area_m2, float)
    if (p.ndim != 3 or p.shape[2] != 2 or min(p.shape) < 1 or area.shape != (p.shape[1],)
            or not np.isfinite(p).all() or not np.isfinite(area).all() or min(area) <= 0):
        raise ValueError("give complex profile pairs on common positive area_m2 samples")
    z = (p[...,0]+1j*p[...,1])*np.sqrt(area)
    norm = np.linalg.norm(z, axis=1)
    if min(norm) <= 0 or not np.isfinite(norm).all():
        raise ValueError("each profile needs finite positive integrated intensity")
    u = z/norm[:,None]
    gram = u @ u.conj().T
    return np.stack((gram.real, gram.imag), axis=-1).tolist()


def cascade(hits, stages, *, source, wavelength_m, optical_offsets_m=None,
            coherence=None, spatial_modes=None):
    """Preserve correlations through a sequence of lossless common-mode couplers."""
    n = len(hits)
    if not stages or type(wavelength_m) not in (int,float) or not 0 < wavelength_m < np.inf:
        raise ValueError("give at least one coupler and positive wavelength_m")
    matrix = np.eye(n, dtype=complex)
    results = []
    for stage in stages:
        if set(stage)-{"unitary","path_m"} or "unitary" not in stage:
            raise ValueError("give unitary and optional input path_m per stage")
        path = np.asarray(stage.get("path_m", np.zeros(n)), float)
        pairs = np.asarray(stage["unitary"], float)
        if (path.shape != (n,) or not np.isfinite(path).all() or pairs.shape != (n,n,2)
                or not np.isfinite(pairs).all()):
            raise ValueError("align stage paths and complex matrix with ports")
        phase = np.exp(2j*np.pi*(np.remainder(path, wavelength_m)/wavelength_m))
        matrix = ((pairs[...,0]+1j*pairs[...,1])*phase) @ matrix
        results.append(combine(hits, source=source, wavelength_m=wavelength_m,
                               unitary=np.stack((matrix.real, matrix.imag), axis=-1),
                               optical_offsets_m=optical_offsets_m, coherence=coherence,
                               spatial_modes=spatial_modes, cross_output=True))
    return results


def combine(hits, *, source, wavelength_m, unitary, optical_offsets_m=None, coherence=None,
            spatial_modes=None, cross_output=False):
    """Combine matched coherent Jones ports with a polarization-neutral scattering matrix."""
    from ._instrument_jones import initial

    n = len(hits)
    if (n < 2 or not isinstance(source, str) or not source.strip()
            or type(wavelength_m) not in (float, int) or not 0 < wavelength_m < np.inf):
        raise ValueError("provide coherent source, wavelength_m and two or more input ports")
    if any(h.get("wavelength_m", wavelength_m) != wavelength_m for h in hits):
        raise ValueError("match wavelength_m on all input ports")
    if optical_offsets_m is None:
        optical_offsets_m = [h.get("optical_path_m") for h in hits]
    offsets = np.asarray(optical_offsets_m, float)
    pairs = np.asarray(unitary, float)
    if (offsets.shape != (n,) or not np.isfinite(offsets).all()
            or pairs.shape != (n, n, 2) or not np.isfinite(pairs).all()):
        raise ValueError("give optical offsets and a square matrix of real/imaginary pairs")
    matrix = pairs[..., 0]+1j*pairs[..., 1]
    if not np.allclose(matrix.conj().T @ matrix, np.eye(n), rtol=0, atol=1e-10):
        raise ValueError("provide a unitary matrix including all output ports")
    if any(h.get("jones_xyz") is None or "coherency_xyz" in h for h in hits):
        raise ValueError("use pure jones_xyz inputs with known relative phases")
    directions = np.asarray([h["incident_direction"] for h in hits], float)
    watts = np.asarray([h["incident_W"] for h in hits], float)
    if (directions.shape != (n, 3) or not np.isfinite(directions).all()
            or abs(np.linalg.norm(directions[0])-1) > 1e-10
            or not np.allclose(directions, directions[0], rtol=0, atol=1e-10)
            or watts.shape != (n,) or not np.isfinite(watts).all() or min(watts) < 0):
        raise ValueError("align port directions and give finite nonnegative incident_W")
    vectors = np.asarray(initial(dict(directions=directions, jones_xyz=[h["jones_xyz"] for h in hits])))
    phase = 2*np.pi*(np.remainder(offsets, wavelength_m)/wavelength_m)
    fields = (vectors[..., 0]+1j*vectors[..., 1])*(np.sqrt(watts)*np.exp(1j*phase))[:, None]
    if type(cross_output) is not bool:
        raise ValueError("cross_output must be boolean")
    if coherence is not None or spatial_modes is not None or cross_output:
        # Gamma_ij = E[a_i conj(a_j)] for random scalar launch factors.
        # Factor before summation so dark-port powers remain nonnegative.
        raw = (np.asarray(coherence, float) if coherence is not None
               else np.stack((np.ones((n,n)), np.zeros((n,n))), axis=-1))
        if raw.shape != (n, n, 2) or not np.isfinite(raw).all():
            raise ValueError("give coherence as a square matrix of finite real/imaginary pairs")
        gamma = raw[..., 0]+1j*raw[..., 1]
        values, axes = np.linalg.eigh((gamma+gamma.conj().T)/2)
        if (np.max(abs(gamma-gamma.conj().T)) > 1e-10
                or np.max(abs(gamma.diagonal()-1)) > 1e-10 or min(values) < -1e-10):
            raise ValueError("coherence must be Hermitian positive semidefinite with unit diagonal")
        details = {}
        if spatial_modes is not None:
            overlap = mode_overlap(**spatial_modes)
            if len(overlap) != n:
                raise ValueError("give one sampled profile per port")
            details["mode_overlap"] = overlap
            g = np.asarray(overlap)
            gamma *= g[...,0]+1j*g[...,1]
            values, axes = np.linalg.eigh((gamma+gamma.conj().T)/2)
        modes = axes*np.sqrt(np.maximum(values, 0.))
        if cross_output:
            amplitudes = np.einsum("oi,ip,im->opm", matrix, fields, modes)
            cross = np.einsum("ipm,jqm->ijpq", amplitudes, amplitudes.conj())
            details["cross_xyz_W"] = np.stack((cross.real, cross.imag), axis=-1).tolist()
        ports = []
        for row, incoherent in zip(matrix, abs(matrix)**2 @ watts):
            amplitudes = fields.T @ (row[:, None]*modes)
            c = amplitudes @ amplitudes.conj().T
            value = float(c.trace().real)
            polarization = np.stack((c.real, c.imag), axis=-1)/value if value else None
            ports.append(dict(incident_direction=directions[0].tolist(), incident_W=value,
                              incoherent_W=float(incoherent), interference_W=float(value-incoherent),
                              coherency_xyz=None if value == 0 else polarization.tolist()))
        return dict(source=source, wavelength_m=wavelength_m, optical_offsets_m=offsets.tolist(),
                    coherence=raw.tolist(), **details, unitary=pairs.tolist(), input_W=float(watts.sum()),
                    ports=ports, balance_error_W=float(watts.sum()-sum(p["incident_W"] for p in ports)))
    outgoing = matrix @ fields
    power = np.sum(abs(outgoing)**2, axis=1)
    ports = []
    for field, value, incoherent in zip(outgoing, power, abs(matrix)**2 @ watts):
        unit = field/np.sqrt(value) if value else None
        ports.append(dict(incident_direction=directions[0].tolist(), incident_W=float(value),
                          incoherent_W=float(incoherent), interference_W=float(value-incoherent),
                          jones_xyz=None if unit is None else np.column_stack((unit.real, unit.imag)).tolist()))
    return dict(source=source, wavelength_m=wavelength_m, optical_offsets_m=offsets.tolist(),
                unitary=pairs.tolist(), input_W=float(watts.sum()), ports=ports,
                balance_error_W=float(watts.sum()-power.sum()))


def lens_port(refraction, ray, *, jones_xyz, power_W, plane_z_m=None, return_index=None):
    """Sample a transmitted ray downstream or a traced return on its upstream plane."""
    from ._instrument_jones import initial

    if (type(ray) is not int or not 0 <= ray < len(refraction["displaced"])
            or type(power_W) not in (int, float) or not 0 <= power_W < np.inf
            or (return_index is None and (type(plane_z_m) not in (int, float) or not np.isfinite(plane_z_m)))):
        raise ValueError("give a ray index, nonnegative power_W and finite plane_z_m")
    data = refraction["displaced"][ray]
    if return_index is not None:
        if (type(return_index) is not int or not 0 <= return_index < len(data.get("returns", []))
                or plane_z_m is not None or "wavelength_m" not in refraction):
            raise ValueError("select a traced return with path_optic and omit plane_z_m")
        response = data["returns"][return_index]
        if response["status"] != "returned":
            raise ValueError("return did not reach the observation plane")
    elif data["status"] != "transmitted" or "path" not in data or "wavelength_m" not in refraction:
        raise ValueError("require a transmitted ray with path_optic and wavelength_m")
    else:
        response = data["transmission"]
    launch = refraction["directions"][ray]
    raw = np.asarray(initial(dict(directions=[launch], jones_xyz=[jones_xyz]))[0])
    operator = np.asarray(response["real"])+1j*np.asarray(response["imag"])
    field = operator @ (raw[:, 0]+1j*raw[:, 1])
    gain = np.linalg.norm(field)
    if not gain:
        raise ValueError("zero transmitted amplitude")
    field /= gain
    if return_index is not None:
        return dict(source=refraction["source"], frame=refraction["frame"], ray=ray,
                    wavelength_m=refraction["wavelength_m"], optical_path_m=response["optical_path_m"],
                    point_m=response["point_m"], incident_direction=response["direction"],
                    incident_W=float(power_W*gain**2), return_index=return_index,
                    jones_xyz=np.column_stack((field.real, field.imag)).tolist())
    back, front = data["hits"]
    entry = np.linalg.norm(np.subtract(back["point_m"], refraction["origins_m"][ray]))
    direction = np.asarray(front["direction"])
    if direction[2] <= 0 or plane_z_m < front["point_m"][2]:
        raise ValueError("place the observation plane downstream along +z")
    exit_length = (plane_z_m-front["point_m"][2])/direction[2]
    optical = (entry+exit_length)*refraction["ambient_index"]+data["path"]["optical_path_m"]
    return dict(source=refraction["source"], frame=refraction["frame"], ray=ray,
                wavelength_m=refraction["wavelength_m"], optical_path_m=float(optical),
                point_m=(front["point_m"]+exit_length*direction).tolist(),
                incident_direction=direction.tolist(), incident_W=float(power_W*gain**2),
                jones_xyz=np.column_stack((field.real, field.imag)).tolist())


def grid_cascade(hits, stages, *, profiles, pitch_m, source, wavelength_m,
                 optical_offsets_m=None, coherence=None, finite=False, exposure_s=None):
    """Relay periodic envelopes, finite pixel shifts or padded vector angular spectra."""
    from ._instrument_jones import initial

    if exposure_s is not None and (type(exposure_s) not in (int,float) or not 0 < exposure_s < np.inf):
        raise ValueError("give a positive finite exposure_s")
    n = len(hits)
    p = np.asarray(profiles, float)
    pitch = np.asarray(pitch_m, float)
    if (not stages or p.ndim != 4 or p.shape[0] != n or p.shape[-1] != 2
            or min(p.shape[1:3]) < 1 or pitch.shape != (2,) or min(pitch) <= 0
            or not np.isfinite(pitch).all() or not np.isfinite(p).all()):
        raise ValueError("give stages, port by y by x complex profiles and positive xy pitch_m")
    identity = np.stack((np.eye(n), np.zeros((n,n))), axis=-1)
    launch = combine(hits, source=source, wavelength_m=wavelength_m, unitary=identity,
                     optical_offsets_m=optical_offsets_m, coherence=coherence, cross_output=True)
    gamma = np.asarray(launch["coherence"])
    gamma = gamma[...,0]+1j*gamma[...,1]
    values, axes = np.linalg.eigh((gamma+gamma.conj().T)/2)
    factors = axes*np.sqrt(np.maximum(values,0.))
    directions = np.asarray([h["incident_direction"] for h in hits])
    j = np.asarray(initial(dict(directions=directions, jones_xyz=[h["jones_xyz"] for h in hits])))
    jones = j[...,0]+1j*j[...,1]
    watts = np.asarray([h["incident_W"] for h in hits])
    offsets = np.asarray(launch["optical_offsets_m"])
    envelope = p[...,0]+1j*p[...,1]
    norm = np.linalg.norm(envelope,axis=(1,2))
    if min(norm) <= 0 or not np.isfinite(norm).all():
        raise ValueError("each launch profile needs positive finite norm")
    scale = np.sqrt(watts)*np.exp(2j*np.pi*(offsets % wavelength_m)/wavelength_m)/norm
    field = np.einsum("i,iyx,ip,im->ipmyx",scale,envelope,jones,factors)
    fx = np.fft.fftfreq(p.shape[2],pitch[0])
    fy = np.fft.fftfreq(p.shape[1],pitch[1])[:,None]
    results = []
    if type(finite) is not bool:
        raise ValueError("finite must be boolean")
    absorbed = escaped = reflected = filtered = 0.
    for stage in stages:
        if set(stage)-{"unitary","path_m","walkoff_m","fresnel_m","absorptance","reflectance","angular_m","padding"} or "unitary" not in stage:
            raise ValueError("give a unitary coupler and optional path_m, walkoff_m, fresnel_m, absorptance")
        pairs = np.asarray(stage["unitary"],float)
        path = np.asarray(stage.get("path_m",np.zeros(n)),float)
        shift = np.asarray(stage.get("walkoff_m",np.zeros((n,2))),float)
        z = np.asarray(stage.get("fresnel_m",np.zeros(n)),float)
        if (pairs.shape != (n,n,2) or path.shape != (n,) or z.shape != (n,) or shift.shape != (n,2)
                or any(not np.isfinite(a).all() for a in (pairs,path,shift,z))):
            raise ValueError("align stage arrays with input ports")
        u = pairs[...,0]+1j*pairs[...,1]
        if not np.allclose(u.conj().T @ u,np.eye(n),atol=1e-10,rtol=0):
            raise ValueError("unitary stage required")
        details = {}
        if "padding" in stage and "angular_m" not in stage:
            raise ValueError("padding requires angular_m")
        if "angular_m" in stage:
            from ._angular import propagate
            if not finite or "fresnel_m" in stage or not np.allclose(
                    directions,[0,0,1],atol=1e-12,rtol=0):
                raise ValueError("angular_m requires finite +z ports without fresnel_m")
            incoming, details = propagate(field,pitch,wavelength_m,path,stage["angular_m"],
                                          shift,stage.get("padding",3))
            escaped += sum(details["escaped_W"])
            filtered += sum(details["nonpropagating_W"])+sum(details["parallel_W"])
            details.update(cumulative_escaped_W=escaped)
        elif finite:
            pixels = shift/pitch
            if np.any(z) or not np.allclose(pixels,np.rint(pixels),atol=1e-9,rtol=0):
                raise ValueError("finite window needs integer pixel shifts and zero fresnel_m")
            incoming = np.zeros_like(field)
            ny,nx = field.shape[-2:]
            losses = []
            for port,(dx,dy) in enumerate(np.rint(pixels)):
                dx,dy = int(dx),int(dy)
                keep = np.zeros((ny,nx),bool)
                if abs(dx)<nx and abs(dy)<ny:
                    keep[max(0,-dy):min(ny,ny-dy),max(0,-dx):min(nx,nx-dx)] = True
                    phase = np.exp(2j*np.pi*(path[port]%wavelength_m)/wavelength_m)
                    incoming[port] = phase*np.roll(field[port]*keep,(dy,dx),axis=(-2,-1))
                losses.append(float(np.sum(abs(field[port]*(~keep))**2)))
            escaped += sum(losses)
            details.update(escaped_W=losses,cumulative_escaped_W=escaped)
        else:
            # Keep the carrier independent of envelope diffraction distance.
            cycles = ((path % wavelength_m)[:,None,None]/wavelength_m
                      -shift[:,0,None,None]*fx-shift[:,1,None,None]*fy
                      -.5*wavelength_m*z[:,None,None]*(fx**2+fy**2))
            spectra = np.fft.fft2(field)*np.exp(2j*np.pi*cycles)[:,None,None,:,:]
            incoming = np.fft.ifft2(spectra)
        if filtered or "angular_m" in stage:
            details["cumulative_filtered_W"] = filtered
        if "absorptance" in stage or "reflectance" in stage:
            masks = []
            for key in ("absorptance","reflectance"):
                mask = np.asarray(stage.get(key,np.zeros(envelope.shape)),float)
                if (mask.shape != envelope.shape or not np.isfinite(mask).all() or mask.min()<0):
                    raise ValueError("give nonnegative absorptance and reflectance per port, y and x")
                masks.append(mask)
            a,r = masks
            if (a+r).max()>1:
                raise ValueError("absorptance plus reflectance exceeds unity")
            incident = np.sum(abs(incoming)**2,axis=(1,2))
            heat = a*incident
            absorbed += float(heat.sum())
            details.update(absorbed_pixel_W=heat.tolist(), absorbed_W=heat.sum(axis=(1,2)).tolist())
            if "reflectance" in stage:
                back = r*incident
                reflected += float(back.sum())
                details.update(reflected_pixel_W=back.tolist(), reflected_W=back.sum(axis=(1,2)).tolist())
            incoming *= np.sqrt(1-(a+r))[:,None,None,:,:]
        if reflected or "reflectance" in stage:
            details["cumulative_reflected_W"] = reflected
        if absorbed or "absorbed_W" in details:
            details["cumulative_absorbed_W"] = absorbed
        field = np.einsum("oi,ipmyx->opmyx",u,incoming)
        power = np.sum(abs(field)**2,axis=(1,2))
        cross = np.einsum("ipmyx,jqmyx->ijpq",field,field.conj())
        if exposure_s is not None:
            details["energy"] = dict(exposure_s=exposure_s, launch_J=float(watts.sum()*exposure_s),
                                     port_J=(power.sum(axis=(1,2))*exposure_s).tolist(),
                                     cumulative_escaped_J=float(escaped*exposure_s),
                                     cumulative_filtered_J=float(filtered*exposure_s),
                                     cumulative_absorbed_J=float(absorbed*exposure_s),
                                     cumulative_reflected_J=float(reflected*exposure_s))
        results.append(dict(source=source, wavelength_m=wavelength_m, pitch_m=pitch.tolist(),
            pixel_W=power.tolist(), port_W=power.sum(axis=(1,2)).tolist(),
            cross_xyz_W=np.stack((cross.real,cross.imag),axis=-1).tolist(),
            balance_error_W=float(watts.sum()-power.sum()-absorbed-escaped-reflected-filtered), **details))
    return results


def lens_returns(refraction, ray, *, jones_xyz, power_W, spatial_modes=None):
    """Superpose parallel returns at the traced plane with their optical phases."""
    return _lens_plane(refraction, ray, jones_xyz, power_W, spatial_modes, False)


def lens_transmissions(refraction, ray, *, jones_xyz, power_W, spatial_modes=None):
    """Superpose parallel direct and multiply transmitted rays at the downstream plane."""
    return _lens_plane(refraction, ray, jones_xyz, power_W, spatial_modes, True)


def lens_reentries(refraction, ray, *, jones_xyz, power_W, spatial_modes=None, include_returns=False):
    """Combine all mirror generations, optionally including the lens-only returns."""
    if type(include_returns) is not bool:
        raise ValueError("include_returns must be boolean")
    return _lens_plane(refraction, ray, jones_xyz, power_W, spatial_modes, True,
                       external=True, include_returns=include_returns)


def lens_cavity(refraction, ray, *, jones_xyz, power_W, coherent=False):
    """Account for mirror heat and directional powers in one finite displaced trace.

    Coherent accounting requires coincident, parallel paths within each port.
    The signed residual includes omitted orders, misses and obstruction.
    """
    if type(coherent) is not bool:
        raise ValueError("coherent must be boolean")
    field = _lens_launch(refraction, ray, jones_xyz, power_W)
    data = refraction["displaced"][ray]
    if "reentries" not in data:
        raise ValueError("enable external_mirror")
    if coherent and refraction.get("absorption_per_m"):
        raise ValueError("distributed absorption requires incoherent paths")
    lens_heat = np.zeros(refraction.get("lens_nodes", 0))
    ports = dict(upstream=[], incident=[], reflected=[], escaped=[], truncated=[])
    for visit in [data]+data["reentries"]:
        if visit["status"] in ("edge_front", "edge_back", "unresolved"):
            raise ValueError("unresolved cavity trace")
        for loss in visit.get("losses", []):
            amplitude = (np.asarray(loss["real"])+1j*np.asarray(loss["imag"])) @ field
            lens_heat[loss["nodes"]] += np.vdot(amplitude, amplitude).real*np.asarray(loss["absorbed_fraction"])
        first = visit is data
        if not first:
            ports["reflected"].append(visit)
        for key in (("returns", "transmissions") if first else ("upstream", "downstream")):
            for beam in visit.get(key, []):
                if beam["status"] in ("edge_return", "unresolved"):
                    raise ValueError("unresolved cavity trace")
                if beam["status"] not in ("returned", "transmitted"):
                    continue
                port = beam.get("mirror_action", "upstream")
                if port in ("reflected", "absorbed"):
                    port = "incident"
                ports[port].append(beam)

    wavelength = refraction["wavelength_m"]
    result = dict(source=refraction["source"], frame=refraction["frame"], ray=ray,
                  wavelength_m=wavelength, coherent=coherent, launch_W=power_W,
                  mirror_absorptance=refraction.get("mirror_absorptance", 0.))
    for name, paths in ports.items():
        rays = []
        if paths:
            fields = _lens_fields(paths, field, wavelength)
            if coherent:
                if (not np.allclose([p["point_m"] for p in paths], paths[0]["point_m"], atol=1e-12, rtol=0)
                        or not np.allclose([p["direction"] for p in paths], paths[0]["direction"],
                                           atol=1e-10, rtol=0)):
                    raise ValueError(f"coherent {name} requires coincident parallel paths")
                fields = fields.sum(axis=0, keepdims=True)
            for path, amplitude in zip(paths, fields):
                watts = float(np.vdot(amplitude, amplitude).real)
                rays.append(dict(point_m=path["point_m"], direction=path["direction"],
                                 power_W=watts, flux_xyz_W=(watts*np.asarray(path["direction"])).tolist()))
                if "mirror_hit" in path:
                    rays[-1]["mirror_hit"] = path["mirror_hit"]
        result[name] = dict(paths=len(paths), rays=rays,
                            power_W=sum(r["power_W"] for r in rays),
                            flux_xyz_W=[sum(r["flux_xyz_W"][i] for r in rays) for i in range(3)])
    for hit in result["incident"]["rays"]:
        hit["absorbed_W"] = hit["power_W"]*result["mirror_absorptance"]
    result["absorbed_W"] = result["incident"]["power_W"]*result["mirror_absorptance"]
    if len(lens_heat):
        result.update(lens_power_W=lens_heat.tolist(), lens_absorbed_W=float(lens_heat.sum()))
    result["residual_W"] = power_W-result["absorbed_W"]-float(lens_heat.sum())-sum(
        result[p]["power_W"] for p in ("upstream", "escaped", "truncated"))
    return result


def lens_spot(lens, *, x_edges_m, y_edges_m, z_m, directions, jones_xyz, source,
              frame, wavelength_m, pixel_W=None, irradiance_W_m2=None, subdivisions=1):
    """Sample an external, piecewise constant xy power map on the launch plane."""
    from ._instrument_jones import initial

    x, y = np.asarray(x_edges_m, float), np.asarray(y_edges_m, float)
    if (not isinstance(source, str) or not source.strip() or frame != lens["frame"]
            or wavelength_m != lens["refraction"]["path_optic"]["wavelength_m"]):
        raise ValueError("give spot source and matching lens frame and wavelength_m")
    if (type(subdivisions) is not int or subdivisions < 1
            or type(z_m) not in (int, float) or not np.isfinite(z_m)
            or any(a.ndim != 1 or len(a) < 2 or not np.isfinite(a).all()
                   or min(np.diff(a)) <= 0 for a in (x, y))):
        raise ValueError("give increasing xy edges, finite z_m and positive integer subdivisions")
    if (pixel_W is None) == (irradiance_W_m2 is None):
        raise ValueError("choose pixel_W or irradiance_W_m2 on the xy plane")
    area = np.outer(np.diff(y), np.diff(x))
    watts = np.asarray(pixel_W if pixel_W is not None else irradiance_W_m2, float)
    if watts.shape != area.shape:
        raise ValueError("give one value per y,x pixel")
    if pixel_W is None:
        watts = watts*area
    if not np.isfinite(watts.sum()) or watts.min() < 0 or watts.max() == 0:
        raise ValueError("give nonnegative finite spot powers with positive total")

    def broadcast(value, shape):
        raw = np.asarray(value, float)
        if raw.shape not in (shape, area.shape+shape):
            raise ValueError("give a single direction and polarization or one per y,x pixel")
        return np.broadcast_to(raw, area.shape+shape)[watts > 0]

    axes = broadcast(directions, (3,))
    if not np.isfinite(axes).all() or min(axes[:,2]) <= 0:
        raise ValueError("give finite spot directions towards +z")
    axes /= np.linalg.norm(axes, axis=1)[:,None]
    states = initial(dict(directions=axes, jones_xyz=broadcast(jones_xyz, (3,2))))
    origins, rays, launches, pixels = [], [], [], []
    offsets = (np.arange(subdivisions)+.5)/subdivisions
    for (j,i), axis, state in zip(np.argwhere(watts > 0), axes, states):
        for v in offsets:
            for u in offsets:
                origins.append([float(x[i]+(x[i+1]-x[i])*u), float(y[j]+(y[j+1]-y[j])*v), z_m])
                rays.append(axis.tolist())
                launches.append(dict(ray=len(launches), jones_xyz=state,
                                     power_W=float(watts[j,i]/subdivisions**2)))
                pixels.append([int(j), int(i)])
    optics = dict(lens["refraction"], origins_m=origins, directions=rays)
    return dict(lens=dict(lens, refraction=optics), launches=launches, source=source,
                pixels_yx=pixels, pixel_W=watts.tolist(), launch_W=float(watts.sum()))


def lens_field(lens, *, x_edges_m, y_edges_m, z_m, directions, electric_V_m,
               magnetic_A_m, source, frame, wavelength_m, subdivisions=1):
    """Split peak phasors into local counterpropagating waves and launch +z only."""
    from scipy.constants import mu_0, c

    x, y = np.asarray(x_edges_m, float), np.asarray(y_edges_m, float)
    if any(a.ndim != 1 or len(a) < 2 for a in (x,y)):
        raise ValueError("give xy pixel edges")
    area = np.outer(np.diff(y), np.diff(x))
    shape = area.shape+(3,)
    d = np.asarray(directions, float)
    if d.shape not in ((3,), shape) or not np.isfinite(d).all() or np.any(d[...,2] <= 0):
        raise ValueError("give one +z direction or one per y,x pixel")
    d = np.broadcast_to(d, shape)
    d = d/np.linalg.norm(d, axis=-1, keepdims=True)
    index = lens["refraction"].get("ambient_index", 1.)
    if type(index) not in (int,float) or not 0 < index < np.inf:
        raise ValueError("give a positive ambient_index")
    impedance = mu_0*c/index

    def vector(raw):
        a = np.asarray(raw, float)
        if a.shape != shape+(2,) or not np.isfinite(a).all():
            raise ValueError("give finite y,x,xyz,real/imaginary peak phasors")
        field = a[...,0]+1j*a[...,1]
        if np.any(abs((field*d).sum(axis=-1)) > 1e-10*np.linalg.norm(field, axis=-1)):
            raise ValueError("both phasors must be transverse to the local axis")
        return field

    e, h = vector(electric_V_m), vector(magnetic_A_m)
    difference = impedance*np.cross(h,d)
    forward = (e+difference)/2
    reverse = (e-difference)/2
    scale = area*d[...,2]/(2*impedance)
    norm = np.linalg.norm(forward, axis=-1)
    watts = scale*norm**2
    states = forward/np.where(norm > 0, norm, 1.)[...,None]
    sampled = lens_spot(lens, x_edges_m=x, y_edges_m=y, z_m=z_m, directions=d,
                        jones_xyz=np.stack((states.real, states.imag), axis=-1),
                        source=source, frame=frame, wavelength_m=wavelength_m,
                        pixel_W=watts, subdivisions=subdivisions)
    backward = scale*np.linalg.norm(reverse, axis=-1)**2
    flux = .5*np.cross(e, h.conj()).real
    net = flux[...,2]*area
    sampled.update(reverse_pixel_W=backward.tolist(), reverse_W=float(backward.sum()),
                   poynting_xyz_W_m2=flux.tolist(), net_pixel_W=net.tolist(),
                   net_W=float(net.sum()), impedance_ohm=impedance,
                   closure_W=float(np.abs(net-watts+backward).sum()))
    return sampled


def aperture_spot(lens, packet, *, translation_m, frame, subdivisions=1):
    """Approximate a Photonics finite_aperture vector plane by local flux rays."""
    forward = packet.get("method") == "periodic_angular_spectrum" and packet.get("direction") == "forward"
    if ((packet.get("method") != "vector_half_space" and not forward) or packet.get("status") != "propagated"
            or "origin_nm" not in packet or "output_z_nm" not in packet):
        raise ValueError("give a propagated finite_aperture vector plane in parallel xyz axes")
    plane = packet["plane"]
    wave = lens["refraction"]["path_optic"]["wavelength_m"]
    if (plane["field_unit_v_m"] != 1 or plane["n"] != lens["refraction"].get("ambient_index", 1.)
            or not np.isclose(plane["wavelength_nm"]*1e-9, wave, rtol=1e-14, atol=0)):
        raise ValueError("match SI scale, ambient index and wavelength")
    shift = np.asarray(translation_m, float)
    origin = np.asarray([*packet["origin_nm"], packet["output_z_nm"]], float)
    if shift.shape != (3,) or origin.shape != (3,):
        raise ValueError("give xyz translation_m and first sample position")
    center = origin*1e-9+shift

    def vector(parts):
        a = np.stack(parts, axis=-2).astype(float)
        if a.ndim != 4 or a.shape[-2:] != (3,2) or not np.isfinite(a).all():
            raise ValueError("give finite complex xyz grids")
        return a[...,0]+1j*a[...,1]

    e = vector([plane["ex"], plane["ey"], packet["ez_V_m"]])
    h = vector([packet["H_A_m"][key] for key in "xyz"])
    recorded = np.asarray(packet["flux_z_W_m2"], float)
    if e.shape != h.shape or recorded.shape != e.shape[:2]:
        raise ValueError("match electric, magnetic and normal flux grids")
    flux = .5*np.cross(e, h.conj()).real
    if not np.allclose(recorded, flux[...,2], rtol=1e-12, atol=0):
        raise ValueError("signed normal flux disagrees with phasors")
    magnitude = np.linalg.norm(flux, axis=-1, keepdims=True)
    if np.any(flux[...,2] < 0) or np.any((flux[...,2] == 0) & (magnitude[...,0] > 0)):
        raise ValueError("backflow or grazing flux cannot launch a forward ray")
    axis = np.where(magnitude > 0, flux/np.where(magnitude > 0, magnitude, 1.), [0,0,1])
    parallel = (e*axis).sum(axis=-1, keepdims=True)
    transverse = e-parallel*axis
    norm = np.linalg.norm(transverse, axis=-1, keepdims=True)
    jones = transverse/np.where(norm > 0, norm, 1.)
    ny, nx = recorded.shape
    x = center[0]+(np.arange(nx+1)-.5)*plane["dx_nm"]*1e-9
    y = center[1]+(np.arange(ny+1)-.5)*plane["dy_nm"]*1e-9
    result = lens_spot(lens, x_edges_m=x, y_edges_m=y, z_m=float(center[2]),
                       directions=axis, jones_xyz=np.stack((jones.real,jones.imag), axis=-1),
                       source=packet["source"], frame=frame, wavelength_m=wave,
                       irradiance_W_m2=flux[...,2], subdivisions=subdivisions)
    intensity = np.sum(abs(e)**2, axis=-1)
    fraction = abs(parallel[...,0])**2/np.where(intensity > 0, intensity, 1.)
    result.update(poynting_xyz_W_m2=flux.tolist(), longitudinal_E2_fraction=fraction.tolist(),
                  translation_m=shift.tolist(), first_center_m=center.tolist())
    return result


def spot_feedback(lens, *, spot, **feedback):
    """Retrace a sampled spot and resolve the final cavity budget by launch pixel."""
    sampled = lens_spot(lens, **spot)
    out = mirror_feedback(sampled["lens"], launches=sampled["launches"], **feedback)
    maps = {key: np.zeros_like(sampled["pixel_W"])
            for key in ("absorbed_W", "upstream_W", "escaped_W", "truncated_W", "residual_W")}
    for (j,i), budget in zip(sampled["pixels_yx"], out["budgets"]):
        for key in ("absorbed_W", "residual_W"):
            maps[key][j,i] += budget[key]
        for port in ("upstream", "escaped", "truncated"):
            maps[port+"_W"][j,i] += budget[port]["power_W"]
    out["spot"] = dict(source=sampled["source"], launch_W=sampled["launch_W"],
                       pixel_W=sampled["pixel_W"], pixels_yx=sampled["pixels_yx"],
                       **{key: value.tolist() for key, value in maps.items()})
    return out


def mirror_feedback(lens, *, mirror, triangles, network, reference_K, launches,
                    tolerance_W, max_iterations=30, relaxation=1.):
    """Iterate steady P1 mirror loads until the retraced nodal L1 error is small."""
    if "times_s" in network:
        raise ValueError("give steady nodal network inputs without power_W")
    return _mirror_step(lens, mirror, triangles, network, reference_K, launches,
                        tolerance_W, max_iterations, relaxation)


def _coolant_schedule(stream, count):
    row = dict(stream)
    for key in ("inlet_K", "mass_rate_kg_s", "capacity_rate_W_K"):
        if key in row:
            values = np.asarray(row[key], float)
            if values.ndim:
                if values.shape != (count,):
                    raise ValueError(f"coolant {key} requires a scalar or one value per interval")
                row[key] = values
    if "feeds" in row:
        row["feeds"] = [_coolant_schedule(feed, count) for feed in row["feeds"]]

    def at(i):
        result = row.copy()
        for key in ("inlet_K", "mass_rate_kg_s", "capacity_rate_W_K"):
            if key in row and np.ndim(row[key]):
                result[key] = float(row[key][i])
        if "feeds" in row:
            result["feeds"] = [feed(i) for feed in row["feeds"]]
        return result

    return at


def mirror_transient(lens, *, mirror, triangles, network, reference_K, launches,
                     times_s, tolerance_W, launch_scale=None, extra_power_W=None,
                     max_iterations=30, relaxation=1., auxiliary_nodes=0, cooling=None):
    """Advance a joint mirror-then-lens network with implicit optical feedback.

    Append auxiliary thermal nodes after the lens. Coolant rates and inlets
    accept scalar or interval values. Alternatively supply a pressure-driven
    cooling circuit (lens_cooling.solve). Give initial_K and capacity_J_K. Each
    interval accepts a common multiplier for all launch powers and a separate
    nodal background load. Each trial starts from the last accepted state.
    """
    from .lens_clamp import geometry

    if (lens.get("kind") != "lens_clamp" or {"delta_K", "thermal"} & lens.keys()
            or "contact" in lens["seat"]):
        raise ValueError("give a bonded lens_clamp without delta_K or thermal")
    if ({"times_s", "extra_power_W", "grid", "power_W"} & network.keys()
            or "initial_K" not in network or network.get("integrator", "backward_euler") != "backward_euler"):
        raise ValueError("give a backward Euler network with initial_K and separate times_s and loads")
    times = np.asarray(times_s, float)
    if (times.ndim != 1 or len(times) < 2 or times[0] != 0
            or not np.isfinite(times).all() or min(np.diff(times)) <= 0):
        raise ValueError("times_s must start at zero and increase strictly")
    glass, *_ = geometry(lens["frame"], lens["radius_m"], lens["thickness_m"],
                         lens["shape"], lens["curvature_per_m"], lens["clear_radius_m"],
                         lens.get("seat_bands", 1))
    offset = len(mirror["nodes_m"])
    if type(auxiliary_nodes) is not int or auxiliary_nodes < 0:
        raise ValueError("auxiliary_nodes must be a nonnegative integer")
    end = offset+len(glass)
    n = end+auxiliary_nodes
    count = len(times)-1
    scales = np.ones(count) if launch_scale is None else np.asarray(launch_scale, float)
    if scales.shape != (count,) or not np.isfinite(scales).all() or min(scales) < 0:
        raise ValueError("give one finite nonnegative launch_scale per interval")
    if extra_power_W is not None:
        loads = np.asarray(extra_power_W, float)
        if loads.shape != (count, n) or not np.isfinite(loads).all():
            raise ValueError("extra_power_W needs one full network vector per interval")
    launches = list(launches)
    if any(type(a["power_W"]) not in (int, float) or not 0 <= a["power_W"] < np.inf
           for a in launches):
        raise ValueError("give nonnegative finite launch power_W")
    previous = network["initial_K"]
    from . import lens_cooling
    previous_flow = None
    streams = [_coolant_schedule(s, count) for s in network.get("coolant_streams", ())]
    steps = []
    for i, duration in enumerate(np.diff(times)):
        trial = dict(network, times_s=[0., float(duration)], initial_K=previous,
                     coolant_streams=[stream(i) for stream in streams])
        if extra_power_W is not None:
            trial["extra_power_W"] = [loads[i].tolist()]
        active = [dict(a, power_W=a["power_W"]*float(scales[i])) for a in launches]
        if cooling is not None and "flow_times_s" in cooling:
            circuit = dict(cooling, window_s=times[i:i+2].tolist())
            if previous_flow is not None and any(b.get("inertance_Pa_s2_m3") for b in cooling["branches"]):
                circuit["initial_flow_m3_s"] = previous_flow
            clock = np.asarray(circuit["flow_times_s"], float)
            if clock.ndim != 1 or not len(clock) or clock[-1] != times[-1]:
                raise ValueError("flow_times_s must end with times_s")
        else:
            circuit = None if cooling is None else lens_cooling.interval(cooling, i, count, previous_flow)
        row = _mirror_step(lens, mirror, triangles, trial, reference_K, active,
                           tolerance_W, max_iterations, relaxation, size=n, lens_end=end, cooling=circuit)
        if circuit is not None:
            previous_flow = [q[0] for q in row["cooling"]["network"]["flow_m3_s"]]
        previous = row["thermal"]["temperature_K"]
        row.update(time_s=float(times[i+1]), applied_J=float(duration*sum(row["power_W"])),
                   absorbed_J=float(duration*sum(row["retraced_W"])),
                   mirror_absorbed_J=float(duration*sum(row["retraced_W"][:offset])),
                   lens_absorbed_J=float(duration*sum(row["retraced_W"][offset:end])),
                   background_J=0. if extra_power_W is None else float(duration*loads[i].sum()))
        steps.append(row)
    return dict(times_s=times.tolist(), lens_offset=offset, auxiliary_offset=end, frame=lens["frame"],
                reference_K=reference_K, steps=steps)


def _mirror_step(lens, mirror, triangles, network, reference_K, launches,
                 tolerance_W, max_iterations, relaxation, size=None, lens_end=None, cooling=None):
    from collections import Counter
    from itertools import combinations
    from . import thermal

    launches = list(launches)
    if (mirror.get("kind") != "solid" or mirror.get("order", 1) != 1
            or mirror["frame"] != lens["frame"] or "delta_K" in mirror):
        raise ValueError("use a P1 solid in the lens frame without delta_K")
    if (type(max_iterations) is not int or max_iterations < 1 or not launches
            or type(reference_K) not in (int, float) or not 0 < reference_K < np.inf
            or type(tolerance_W) not in (int, float) or not 0 < tolerance_W < np.inf
            or type(relaxation) not in (int, float) or not 0 < relaxation <= 1):
        raise ValueError("give launches, positive reference_K, tolerance_W, max_iterations and relaxation in (0,1]")
    if {"grid", "power_W"} & network.keys():
        raise ValueError("give steady nodal network inputs without power_W")
    optics = lens["refraction"]
    if size is None and optics.get("absorption_per_m"):
        raise ValueError("use mirror_transient for distributed lens absorption")
    if {"dispersion", "mirror_surface"} & optics.keys():
        raise ValueError("feedback sets mirror_surface and requires one wavelength")
    x = np.asarray(mirror["nodes_m"], float)
    face = np.asarray(triangles)
    skin = Counter(tuple(sorted(f)) for cell in mirror["tetrahedra"] for f in combinations(cell, 3))
    if (face.ndim != 2 or face.shape[1] != 3 or not len(face) or face.dtype.kind not in "iu"
            or any(skin[tuple(sorted(f))] != 1 for f in face)
            or len(set(tuple(sorted(f)) for f in face)) != len(face)):
        raise ValueError("give distinct exterior mirror triangles")

    power = np.zeros(len(x) if size is None else size)
    history = []
    for _ in range(max_iterations):
        if cooling is None:
            heat = thermal.solve(power_W=power.tolist(), **network)
        else:
            from . import lens_cooling
            heat, jacket = lens_cooling.solve(network, power.tolist(), lens_end, **cooling)
        delta = np.asarray(heat["temperature_K"])-reference_K
        motion = model(dict(mirror, delta_K=delta[:len(x)].tolist()))
        displaced = x+motion["displacement_m"]
        panel = dict(reference_m=x[face].tolist(), displaced_m=displaced[face].tolist())
        case = dict(lens, refraction=dict(optics, mirror_surface=panel))
        if size is not None:
            case["delta_K"] = delta[len(x):lens_end].tolist()
        glass = model(case)
        ref = glass.pop("refraction")
        budgets = [lens_cavity(ref, **launch) for launch in launches]
        target = np.zeros_like(power)
        for budget in budgets:
            if "lens_power_W" in budget:
                target[len(x):lens_end] += budget["lens_power_W"]
            for ray in budget["incident"]["rays"]:
                hit = ray["mirror_hit"]
                target[face[hit["triangle"]]] += ray["absorbed_W"]*np.asarray(hit["weights"])
        error = float(np.linalg.norm(target-power, ord=1))
        history.append(dict(applied_W=float(power.sum()), absorbed_W=float(target.sum()),
                            mismatch_W=error, peak_K=max(heat["temperature_K"]),
                            upstream_W=sum(b["upstream"]["power_W"] for b in budgets)))
        if cooling is not None:
            history[-1]["cooling_iterations"] = len(jacket["residuals_K"])
        if error <= tolerance_W:
            return dict(history=history, power_W=power.tolist(), retraced_W=target.tolist(),
                        thermal=heat, solid=motion, refraction=ref, budgets=budgets,
                        **({} if cooling is None else {"cooling": jacket}),
                        **({} if size is None else {"lens": glass}))
        power += (target-power)*relaxation
    raise ValueError(f"mirror feedback unresolved after {max_iterations} iterations, mismatch {error} W")


def _lens_launch(refraction, ray, jones_xyz, power_W):
    from ._instrument_jones import initial

    if (type(ray) is not int or not 0 <= ray < len(refraction["displaced"])
            or type(power_W) not in (int, float) or not 0 <= power_W < np.inf
            or "wavelength_m" not in refraction):
        raise ValueError("give a ray, nonnegative power_W and path_optic")
    launch = refraction["directions"][ray]
    raw = np.asarray(initial(dict(directions=[launch], jones_xyz=[jones_xyz]))[0])
    return (raw[:,0]+1j*raw[:,1])*np.sqrt(power_W)


def _lens_fields(paths, field, wavelength):
    offsets = np.array([r["optical_path_m"] for r in paths])
    phase = 2*np.pi*np.remainder(offsets-offsets[0], wavelength)/wavelength
    return np.array([(np.asarray(r["real"])+1j*np.asarray(r["imag"])) @ field
                       for r in paths])*np.exp(1j*phase[:,None])


def _lens_plane(refraction, ray, jones_xyz, power_W, spatial_modes, downstream, external=False, include_returns=False):
    field = _lens_launch(refraction, ray, jones_xyz, power_W)
    data = refraction["displaced"][ray]
    records = data.get("transmissions" if downstream else "returns", [])
    status = "transmitted" if downstream else "returned"
    if (data["status"] in ("edge_front", "unresolved")
            or any(r["status"] in ("edge_return", "unresolved") for r in data.get("returns", [])+records)):
        raise ValueError("unresolved internal return")
    if external:
        if "reentries" not in data:
            raise ValueError("enable external_mirror")
        pairs = []
        records = []
        if include_returns:
            for k, record in enumerate(data.get("returns", [])):
                if record["status"] == "returned":
                    pairs.append([k])
                    records.append(dict(record, status="transmitted"))
        for visit in data["reentries"]:
            if (visit["status"] in ("edge_front", "edge_back", "unresolved")
                    or any(r["status"] in ("edge_return", "unresolved")
                           for r in visit["upstream"]+visit["downstream"])):
                raise ValueError("unresolved external return")
            for k, record in enumerate(visit["upstream"]):
                pairs.append(visit.get("orders", [visit["transmission_index"]])+[k])
                records.append(record)
    ids = [i for i,r in enumerate(records) if r["status"] == status]
    if not ids:
        raise ValueError("no ray reached the plane")
    paths = [records[i] for i in ids]
    direction = paths[0]["direction"]
    if not np.allclose([r["direction"] for r in paths], direction, atol=1e-10, rtol=0):
        raise ValueError("align ray directions before interference")
    wavelength = refraction["wavelength_m"]
    fields = _lens_fields(paths, field, wavelength)
    incoherent = float(np.linalg.norm(fields)**2)
    result = dict(source=refraction["source"], frame=refraction["frame"], ray=ray,
                  return_indices=ids, wavelength_m=wavelength, incident_direction=direction,
                  incoherent_W=incoherent)
    if external:
        result["reentry_indices"] = [pairs[i] for i in result.pop("return_indices")]
    elif downstream:
        result["transmission_indices"] = result.pop("return_indices")
    if spatial_modes is None:
        if not np.allclose([r["point_m"] for r in paths], paths[0]["point_m"], atol=1e-12, rtol=0):
            raise ValueError("supply spatial_modes for separated rays")
        total = fields.sum(axis=0)
        gain = np.linalg.norm(total)
        result.update(point_m=paths[0]["point_m"], optical_path_m=float(paths[0]["optical_path_m"]),
                      jones_xyz=(np.column_stack((total.real,total.imag))/gain).tolist() if gain else None)
        watts = float(gain**2)
    else:
        profiles = np.asarray(spatial_modes["profiles"], float)
        result["mode_overlap"] = mode_overlap(**spatial_modes)
        if len(profiles) != len(ids):
            raise ValueError("give one mode per arriving ray")
        modes = (profiles[...,0]+1j*profiles[...,1])*np.sqrt(spatial_modes["area_m2"])
        amplitudes = fields.T @ (modes/np.linalg.norm(modes, axis=1)[:,None])
        c = amplitudes @ amplitudes.conj().T
        watts = float(c.trace().real)
        result["coherency_xyz"] = None
        if watts:
            result["coherency_xyz"] = (np.stack((c.real,c.imag), axis=-1)/watts).tolist()
    return dict(result, incident_W=watts, interference_W=watts-incoherent)


def guided_cascade(report, orders, power_W, stages, *, source, lengths_m=None, coherence=None, finite=False,
                   exposure_s=None):
    """Launch normalized OS Photonics slab modes into a scalar +z relay."""
    pol = report["polarization"]
    dx = float(report["spacing_nm"])*1e-9
    wavelength = float(report["wavelength_nm"])*1e-9
    x = np.asarray(report["x_nm"],float)
    n = len(orders)
    lengths = np.zeros(n) if lengths_m is None else np.asarray(lengths_m,float)
    if (report["method"] != "cell-centered-flux-sturm" or pol not in ("TE","TM")
            or not 0 < dx < np.inf or not 0 < wavelength < np.inf
            or x.ndim != 1 or len(x)<3 or not np.isfinite(x).all()
            or not np.allclose(np.diff(x)*1e-9,dx,rtol=1e-10,atol=0)
            or lengths.shape != (n,) or not np.isfinite(lengths).all() or len(power_W)!=n):
        raise ValueError("align FDFD slab grid, launch powers and guide lengths")
    modes = {m["order"]:m for m in report["modes"]}
    profiles, hits, audit = [], [], []
    for order, watts, length in zip(orders,power_W,lengths):
        if type(order) is not int or order not in modes:
            raise ValueError("choose a resolved guided order")
        mode = modes[order]
        fields = mode["fields"]
        raw = np.asarray([fields["E_V_m"],fields["H_A_m"]],float)
        if raw.shape != (2,len(x),2) or not np.isfinite(raw).all():
            raise ValueError("provide transverse E and H phasors at cell centers")
        e,h = raw[...,0]+1j*raw[...,1]
        flux = (.5 if pol=="TM" else -.5)*(e*h.conj()).real
        power = float(flux.sum()*dx)
        if (np.any(flux<0) or not 0 < power < np.inf
                or not np.isclose(power,mode["power_W_m"],atol=0,rtol=1e-9)
                or not np.isclose(power,1.,atol=0,rtol=1e-9)
                or not 0 < mode["n_eff"] < np.inf
                or not np.isclose(mode["beta_rad_m"]*wavelength,2*np.pi*mode["n_eff"],rtol=1e-9,atol=0)):
            raise ValueError("check forward W/m normalization and propagation constant")
        envelope = np.sqrt(flux)*np.exp(1j*np.angle(e))
        profiles.append([np.stack((envelope.real,envelope.imag),axis=-1)])
        hits.append(dict(incident_direction=[0,0,1], incident_W=watts,
                         optical_path_m=float(length*mode["n_eff"]),
                         jones_xyz=[[1,0],[0,0],[0,0]] if pol=="TM" else [[0,0],[1,0],[0,0]]))
        audit.append(dict(order=order, power_W_m=power, n_eff=mode["n_eff"],
                          optical_path_m=hits[-1]["optical_path_m"]))
    rows = grid_cascade(hits,stages,profiles=profiles,pitch_m=[dx,dx],source=source,
                        wavelength_m=wavelength,coherence=coherence,finite=finite,exposure_s=exposure_s)
    return dict(polarization=pol, x_nm=x.tolist(), launch=audit, stages=rows,
                warnings=report["warnings"])


def absorber_flux(stage, port, *, nodes_m, faces, origin_m):
    """Average intercepted pixel watts on a disjoint triangulated xy screen."""
    from ._halfplane import clip

    xyz = np.asarray(nodes_m,float)
    ids = np.asarray(faces)
    origin = np.asarray(origin_m,float)
    pitch = np.asarray(stage["pitch_m"],float)
    power = np.asarray(stage["absorbed_pixel_W"],float)
    if (xyz.ndim != 2 or xyz.shape[1]!=3 or not np.isfinite(xyz).all()
            or ids.ndim!=2 or ids.shape[1]!=3 or not len(ids) or ids.dtype.kind not in "iu"
            or ids.min()<0 or ids.max()>=len(xyz) or np.ptp(xyz[ids,2])!=0
            or origin.shape!=(2,) or not np.isfinite(origin).all()
            or pitch.shape!=(2,) or min(pitch)<=0 or not np.isfinite(pitch).all()
            or power.ndim!=3 or type(port) is not int or not 0<=port<len(power)
            or not np.isfinite(power).all() or np.any(power<0)):
        raise ValueError("align screen port, xy origin and planar triangular faces")
    pixels = power[port]
    covered = np.zeros_like(pixels)
    fluxes = []
    for face in ids:
        tri = (xyz[face,:2]-origin)/pitch
        a,b = tri[1:]-tri[0]
        area = abs(a[0]*b[1]-a[1]*b[0])*pitch.prod()/2
        if not area>0:
            raise ValueError("degenerate screen triangle")
        left,bottom = np.maximum(0,np.floor(tri.min(axis=0))).astype(int)
        right,top = np.minimum(pixels.shape[::-1],np.ceil(tri.max(axis=0))).astype(int)
        watts = 0.
        for y in range(bottom,top):
            for x in range(left,right):
                poly = (tri-[x,y]).tolist()
                for plane in ((0,1,0),(1,-1,0),(0,0,1),(1,0,-1)):
                    if not poly:
                        break
                    poly = clip(poly,*plane)
                fraction = abs(sum(u*t-v*s for (u,v),(s,t) in zip(poly,poly[1:]+poly[:1])))/2
                covered[y,x] += fraction
                watts += fraction*pixels[y,x]
        if watts:
            fluxes.append(dict(faces=[face.tolist()], inward_W_m2=float(watts/area)))
    if np.any(abs(covered[pixels>0]-1)>1e-9):
        raise ValueError("require full single coverage of absorbing pixels")
    return fluxes


def _return_hit(tangent, deviation, weights, point, direction):
    """Find the nearest distinct intersection on the same quadratic patch."""
    # Expand exactly about the last hit. In barycentric increments h=(s,t),
    # T h + Q(h) = distance * direction. Q has terms s², st, t².
    a, b, c = tangent
    u, v, w = deviation
    matrix = np.column_stack((b-a, c-a, -direction))
    if abs(np.linalg.det(matrix)) <= 1e-12*np.linalg.norm(b-a)*np.linalg.norm(c-a):
        raise ValueError("same-face return requires a transverse ray")
    coeff = np.linalg.solve(matrix, 4*np.column_stack((u, u-v+w, w)))
    # No nonzero h in the unit triangle can equal a correction smaller
    # than ||h||_inf (each |h_i| <= 1).
    if np.linalg.norm(coeff[:2], ord=np.inf) < 1:
        return None
    best = None
    # h = q*(1,z) or q*(z,1), |z|<=1. Cancel the launch root q=0,
    # eliminate q, and solve the remaining cubic in both charts.
    for i in (0, 1):
        chart = coeff[:, ::-1] if i else coeff
        polynomial = np.r_[chart[1-i], 0.] - np.r_[0., chart[i]]
        if not polynomial.any():
            raise ValueError("non-isolated quadratic roots, refine the face")
        for root in np.roots(polynomial[::-1]):
            if abs(root.imag) > 1e-10 or abs(root.real) > 1+1e-12:
                continue
            z = root.real
            values = chart @ [1., z, z*z]
            if abs(values[i]) < 1-1e-12:
                continue
            s, t, distance = values / values[i]**2
            bary = weights + np.array([-s-t, s, t])
            if min(bary) < -1e-12 or distance <= 0:
                continue
            residual = matrix @ [s,t,distance] - 4*(s*s*u+s*t*(u-v+w)+t*t*w)
            if np.linalg.norm(residual) > 1e-10*np.linalg.norm(matrix[:,:2]):
                raise ValueError("unresolved quadratic return, refine the face")
            if best is None or distance < best["distance_m"]:
                best = dict(status="hit", distance_m=float(distance), weights=bary.tolist(),
                            point_m=(point+distance*direction).tolist())
    return best


def solid_stop(stage, port, *, nodes_m, faces, absorptance, origin_m, frame,
               max_hits, samples=1, displacement_m=None, mid_edges=None,
               mid_displacement_m=None):
    """Terminate a +z grid on opaque P1 or displaced P2 faces in reference order."""
    from .transfer import _edge_correction
    from ._retrace import reflection

    xyz = _xyz(nodes_m,"nodes_m")
    moved = xyz if displacement_m is None else xyz+_xyz(displacement_m,"displacement_m")
    if displacement_m is not None and len(displacement_m)!=len(xyz):
        raise ValueError("align displacement_m with nodes_m")
    tri = np.asarray(faces)
    a = np.asarray(absorptance,float)
    origin = np.asarray(origin_m,float)
    pitch = np.asarray(stage["pitch_m"],float)
    pixels = np.asarray(stage["pixel_W"],float)
    if (not isinstance(frame,str) or not frame.strip() or
            type(samples) is not int or samples<1 or type(max_hits) is not int or max_hits<1
            or tri.ndim!=2 or tri.shape[1]!=3 or tri.dtype.kind not in "iu" or not len(tri)
            or tri.min()<0 or tri.max()>=len(xyz) or a.shape!=(len(tri),)
            or not np.isfinite(a).all() or min(a)<0 or max(a)>1
            or origin.shape!=(3,) or not np.isfinite(origin).all()
            or pitch.shape!=(2,) or not np.isfinite(pitch).all() or min(pitch)<=0
            or pixels.ndim!=3 or type(port) is not int or not 0<=port<len(pixels)
            or not np.isfinite(pixels).all() or np.any(pixels<0)):
        raise ValueError("check grid, frame, triangles, per-face absorptance and ray counts")
    u,v,w = xyz[tri].transpose(1,0,2)
    area = np.linalg.norm(np.cross(v-u,w-u),axis=1)/2
    if min(area)<=0 or len(np.unique(np.sort(tri,axis=1),axis=0))!=len(tri):
        raise ValueError("give distinct nondegenerate reference triangles")
    deviation = None
    if mid_edges is not None or mid_displacement_m is not None:
        if displacement_m is None or mid_edges is None or mid_displacement_m is None:
            raise ValueError("give displacement_m, mid_edges and mid_displacement_m together")
        midweights = np.tile([[.5,.5,0], [0,.5,.5], [.5,0,.5]], (len(tri),1))
        deviation = _edge_correction(tri, np.repeat(tri, 3, axis=0), midweights,
                                     np.asarray(displacement_m), mid_edges,
                                     mid_displacement_m).reshape(-1,3,3)
    ids = np.arange(len(tri))
    heat = np.zeros(len(tri))
    escaped = unresolved = 0.
    paths = []
    for y,x in np.argwhere(pixels[port]>0):
        for j,i in np.ndindex(samples,samples):
            point = origin+np.r_[pitch*[x+(i+.5)/samples,y+(j+.5)/samples],0.]
            direction = np.array([0.,0.,1.])
            power = float(pixels[port,y,x])/samples**2
            hits = []
            active = ids
            returning = None
            for bounce in range(max_hits):
                hit = _hit(moved, xyz, tri[active], point, direction, np.eye(3)[:2],
                           None if deviation is None else deviation[active]) if len(active) else {}
                if returning and returning["distance_m"] < hit.get("distance_m", np.inf):
                    hit = returning  # Keep the previous face.
                elif hit.get("status") == "hit":
                    face = int(active[hit["triangle"]])
                else:
                    escaped += power
                    break
                if hit["distance_m"]<=0:
                    raise ValueError("ambiguous zero-distance hit, refine or offset grid")
                absorbed = a[face]*power
                heat[face] += absorbed
                power -= absorbed
                point = np.asarray(hit["point_m"])
                tangent = moved[tri[face]].copy()
                if deviation is not None:
                    # Differentiate the P2 correction in barycentrics (r,s,t),
                    # with r = 1-s-t. Translate tangent vectors to corner zero.
                    r, s, t = hit["weights"]
                    tangent[1:] += 4*np.array([[r-s,t,-t],[-s,s,r-t]]) @ deviation[face]
                direction = reflection(tangent, direction)
                hits.append(dict(face=face,point_m=point.tolist(),absorbed_W=float(absorbed),
                                 reflected_W=float(power),direction=direction.tolist()))
                if not power:
                    break
                active = ids[ids!=face]
                if deviation is not None and bounce+1 < max_hits:
                    returning = _return_hit(tangent, deviation[face], hit["weights"], point, direction)
            else:
                unresolved += power
            paths.append(dict(pixel_xy=[int(x),int(y)],sample_xy=[i,j],hits=hits))
    fluxes = [dict(faces=[tri[k].tolist()],inward_W_m2=float(heat[k]/area[k]))
              for k in np.flatnonzero(heat)]
    total = float(pixels[port].sum())
    return dict(source=stage["source"],frame=frame,port=port,incident_W=total,paths=paths,
                absorbed_W=heat.tolist(),escaped_W=float(escaped),unresolved_W=float(unresolved),
                balance_error_W=float(total-escaped-unresolved-heat.sum()),fluxes=fluxes)


def normal_absorber(stage, port, absorptance, *, nodes_m, faces, origin_m, exposure_s):
    """Terminate a pre-mask angular port on a planar absorber using signed normal flux."""
    audits = stage["angular_audit"]
    if (type(port) is not int or not 0 <= port < len(audits)
            or type(exposure_s) not in (int, float) or not 0 < exposure_s < np.inf):
        raise ValueError("choose an angular port and positive exposure_s")
    audit = audits[port]
    pixels = np.asarray(audit["normal_pixel_W"], float)
    alpha = np.broadcast_to(np.asarray(absorptance, float), pixels.shape)
    if (pixels.ndim != 2 or not pixels.size or not np.isfinite(pixels).all()
            or not np.isfinite(alpha).all() or alpha.min() < 0 or alpha.max() > 1):
        raise ValueError("require a finite flux map and absorptance between zero and one")
    absorbed = pixels*alpha
    if np.any(absorbed < 0):
        raise ValueError("local backflow on absorber, cannot assign passive heat")
    fluxes = absorber_flux(dict(pitch_m=stage["pitch_m"], absorbed_pixel_W=[absorbed]), 0,
                           nodes_m=nodes_m, faces=faces, origin_m=origin_m)
    full = audit["flux_xyz_W"][2]
    outside = audit["outside_normal_W"]
    watts = float(absorbed.sum())
    rest = float((pixels-absorbed).sum())
    return dict(source=stage["source"], port=port, exposure_s=exposure_s, fluxes=fluxes,
                absorbed_pixel_W=absorbed.tolist(), absorbed_W=watts,
                normal_J=full*exposure_s, outside_J=outside*exposure_s,
                absorbed_J=watts*exposure_s, remaining_J=rest*exposure_s,
                imbalance_J=float((full-outside-watts-rest)*exposure_s))
