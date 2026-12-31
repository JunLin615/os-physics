"""Nearest-hit traversal of moving instrument surfaces."""
import numpy as np

from .transfer import _power
from ._instrument_film import coat
from ._instrument_jones import initial, scatter


def _side(face, index, hit, direction, front, back):
    """Choose the incident-side stack using the current oriented triangle."""
    triangle = face["triangles"][hit["triangle"]]
    a, b, c = np.add(face["points_m"], face["history"][index]["displacement_m"])[triangle]
    if np.cross(b-a, c-a) @ direction > 0:
        if back is None:
            raise ValueError("coating requires a front-facing hit or explicit back_coatings")
        hit["coating_side"] = "back"
        return back
    if front is None:
        raise ValueError("front hit requires explicit coatings")
    hit["coating_side"] = "front"
    return front


def scene_trace(observations, index, names, bundle, path, scene, backend, tolerance_m, volume):
    from .instrument import trace
    if (not isinstance(scene, dict) or set(scene)-{"coatings", "back_coatings", "bulk"} != {"stops", "max_hits"}
            or type(scene["max_hits"]) is not int or scene["max_hits"] < 1
            or not isinstance(scene["stops"], list)
            or any(not isinstance(s, str) or s not in observations for s in scene["stops"])):
        raise ValueError("give named scene stops and positive integer max_hits")
    bulk = None
    if "bulk" in scene:
        from ._instrument_bulk import Bulk
        bulk = Bulk(scene["bulk"], volume, observations[names[0]]["frame"])
    launches = bundle["origins_m"]
    detector = names[-1]
    surfaces = names + scene["stops"]
    if len({tuple(observations[s]["face"]) for s in surfaces}) != len(surfaces):
        raise ValueError("use distinct scene faces")
    absorption = {item["observation"]: item["absorptance"] for item in path[:-1]}
    absorption[names[0]] = bundle["absorptance"]
    coatings = scene.get("coatings", {})
    back = scene.get("back_coatings", {})
    if any(not isinstance(side, dict) or not side.keys() <= absorption.keys()
           or any(not isinstance(law, dict) for law in side.values()) for side in (coatings, back)):
        raise ValueError("coatings require named mirrors")
    laws = [*coatings.values(), *back.values()]
    rays = dict(bundle)
    start_n = rays.pop("incident_n", 1.)
    if type(start_n) not in (int, float) or not 0 < start_n < np.inf:
        raise ValueError("use a positive real incident_n for this bundle")
    del rays["absorptance"]
    state = "coherency_xyz" if "coherency_xyz" in rays else "jones_xyz"
    fields = initial(rays)
    if fields is None and any("channels" in law for law in laws):
        raise ValueError("use jones_xyz or coherency_xyz for polarized channels")
    ids = list(range(len(bundle["power_W"])))
    branches = [("", start_n, 0.) for _ in ids]
    if any(type(law.get("reenter", False)) is not bool for law in laws):
        raise ValueError("use boolean reenter")
    hops, missed, signals, exits = [], [], [], []
    mirrors = blocked = escaped = transmitted = 0.
    for depth in range(scene["max_hits"]+1):
        # Shift only after scattering to reject self intersections at the launch point.
        options = [[] for _ in ids]
        for name in surfaces:
            face = observations[name]
            result = trace(face, index, **rays, absorptance=absorption.get(name, 1.),
                           backend=backend, tolerance_m=tolerance_m)
            if name == names[0]:
                time = result["time_s"]
                if depth == 0:
                    incident = result["incident_W"]
            if face["frame"] != observations[names[0]]["frame"] or result["time_s"] != time:
                raise ValueError("align scene frames and times")
            for hit in result["hits"]:
                i = hit["ray"]
                distance = np.linalg.norm(np.subtract(hit["point_m"], rays["origins_m"][i]))
                options[i].append((distance, name, hit))
        groups = {}
        outgoing = []
        for i, choices in enumerate(options):
            route, medium, opl = branches[i]
            watts = rays["power_W"][i]
            choices.sort(key=lambda item: item[0])
            if bulk is not None:
                length = (np.linalg.norm(np.subtract(choices[0][2]["point_m"], launches[i]))
                          if choices else np.inf)
                watts = bulk.propagate(launches[i], rays["directions"][i], length,
                                       watts, ids[i], route, tolerance_m,
                                       None if fields is None else fields[i])
            if not choices:
                exits.append(dict(ray=ids[i], route=route, power_W=watts, incident_n=medium))
                missed.append(ids[i])
                escaped += watts
                continue
            if len(choices) > 1 and choices[1][0]-choices[0][0] <= tolerance_m:
                raise ValueError("ambiguous nearest scene intersection within tolerance_m")
            if depth == scene["max_hits"]:
                raise ValueError("scene traversal unresolved at max_hits")
            _, name, hit = choices[0]
            if bulk is not None:
                alpha = absorption.get(name, 1.)
                hit.update(absorbed_W=watts*alpha, reflected_W=watts*(1-alpha))
            leg = float(np.linalg.norm(np.subtract(hit["point_m"], launches[i])))
            hit.update(ray=ids[i], route=route, incident_n=medium, incident_W=watts,
                       optical_path_m=opl+medium*leg)
            if fields is not None:
                hit[state] = fields[i]
                hit["incident_direction"] = rays["directions"][i]
            groups.setdefault(name, []).append(hit)
            if name == detector:
                signals.append(hit)
            elif name in absorption:
                coated = name in coatings or name in back
                if watts > 0 and (coated or fields is not None):
                    law = None
                    if coated:
                        law = _side(observations[name], index, hit, rays["directions"][i],
                                    coatings.get(name), back.get(name))
                    if law is not None and medium != law.get("incident_n", 1.):
                        raise ValueError("coating incident_n differs from incoming medium")
                    interact = coat if fields is None else scatter
                    interact(observations[name], index, hit, rays["directions"][i], watts, law)
                    if "transmitted_direction" in hit and hit["transmitted_W"] > 0:
                        outgoing.append((hit, "transmitted", route+"T", hit["transmitted_n"]))
                    else:
                        transmitted += hit["transmitted_W"]
                mirrors += hit["absorbed_W"]
                if hit["reflected_W"] > 0:
                    outgoing.append((hit, "reflected", route+"R", medium))
            else:
                blocked += hit["absorbed_W"]
        for name, hits in groups.items():
            face = observations[name]
            moved = np.add(face["points_m"], face["history"][index]["displacement_m"])
            watts = [h["absorbed_W"] for h in hits]
            heat = _power([h["point_m"] for h in hits], watts, sum(watts), moved,
                          np.asarray(face["triangles"]), tolerance_m)
            if heat["uncovered_indices"]:
                raise ValueError("uncovered scene hit")
            hops.append(dict(depth=depth, observation=name, nodes=face["nodes"],
                             hits=hits, return_heat=heat))
        if not outgoing:
            break
        ids = [h["ray"] for h, *_ in outgoing]
        if fields is not None:
            fields = [list(h[k+"_"+state]) for h, k, *_ in outgoing]
        branches = [(route, n, h["optical_path_m"]) for h, _, route, n in outgoing]
        directions = np.array([h[k+"_direction"] for h, k, *_ in outgoing])
        launches = [h["point_m"] for h, *_ in outgoing]
        origins = np.array(launches) + tolerance_m*directions
        rays = dict(origins_m=origins.tolist(), directions=directions.tolist(),
                    power_W=[h[k+"_W"] for h, k, *_ in outgoing])
    weights = [h["absorbed_W"] for h in signals]
    detected = sum(weights)
    centroid = np.average([h["point_m"] for h in signals], weights=weights, axis=0).tolist() if detected else None
    extra = bulk.audit() if bulk is not None else {}
    return dict(**extra, index=index, time_s=time, hops=hops, incident_W=incident, missed=missed,
                exits=exits, missed_W=escaped, blocked_W=blocked, mirror_absorbed_W=mirrors, detected_W=detected,
                current_A=detected*path[-1]["responsivity_A_W"], centroid_m=centroid,
                transmitted_W=transmitted, balance_error_W=(
                    incident-escaped-mirrors-blocked-detected-transmitted-extra.get("bulk_absorbed_W", 0.)))
