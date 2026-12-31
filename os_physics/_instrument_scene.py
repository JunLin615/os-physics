"""Nearest-hit traversal of moving instrument surfaces."""
import numpy as np

from .transfer import _power
from ._instrument_film import coat


def scene_trace(observations, index, names, bundle, path, scene, backend, tolerance_m):
    from .instrument import trace
    if (not isinstance(scene, dict) or set(scene)-{"coatings"} != {"stops", "max_hits"}
            or type(scene["max_hits"]) is not int or scene["max_hits"] < 1
            or not isinstance(scene["stops"], list)
            or any(not isinstance(s, str) or s not in observations for s in scene["stops"])):
        raise ValueError("give named scene stops and positive integer max_hits")
    detector = names[-1]
    surfaces = names + scene["stops"]
    if len({tuple(observations[s]["face"]) for s in surfaces}) != len(surfaces):
        raise ValueError("use distinct scene faces")
    absorption = {item["observation"]: item["absorptance"] for item in path[:-1]}
    absorption[names[0]] = bundle["absorptance"]
    coatings = scene.get("coatings", {})
    if not isinstance(coatings, dict) or not coatings.keys() <= absorption.keys():
        raise ValueError("coatings require named mirrors")
    rays = dict(bundle)
    del rays["absorptance"]
    ids = list(range(len(bundle["power_W"])))
    hops, missed, signals = [], [], []
    mirrors = blocked = escaped = transmitted = 0.
    for depth in range(scene["max_hits"]+1):
        # Shift only after reflection to reject self intersections at the launch point.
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
        reflected = []
        for i, choices in enumerate(options):
            if not choices:
                missed.append(ids[i])
                escaped += rays["power_W"][i]
                continue
            choices.sort(key=lambda item: item[0])
            if len(choices) > 1 and choices[1][0]-choices[0][0] <= tolerance_m:
                raise ValueError("ambiguous nearest scene intersection within tolerance_m")
            if depth == scene["max_hits"]:
                raise ValueError("scene traversal unresolved at max_hits")
            _, name, hit = choices[0]
            hit["ray"] = ids[i]
            groups.setdefault(name, []).append(hit)
            if name == detector:
                signals.append(hit)
            elif name in absorption:
                if name in coatings and rays["power_W"][i] > 0:
                    coat(observations[name], index, hit, rays["directions"][i],
                         rays["power_W"][i], coatings[name])
                    transmitted += hit["transmitted_W"]
                mirrors += hit["absorbed_W"]
                if hit["reflected_W"] > 0:
                    reflected.append(hit)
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
        if not reflected:
            break
        ids = [h["ray"] for h in reflected]
        directions = np.array([h["reflected_direction"] for h in reflected])
        origins = np.array([h["point_m"] for h in reflected]) + tolerance_m*directions
        rays = dict(origins_m=origins.tolist(), directions=directions.tolist(),
                    power_W=[h["reflected_W"] for h in reflected])
    weights = [h["absorbed_W"] for h in signals]
    detected = sum(weights)
    centroid = np.average([h["point_m"] for h in signals], weights=weights, axis=0).tolist() if detected else None
    return dict(index=index, time_s=time, hops=hops, incident_W=incident, missed=missed,
                missed_W=escaped, blocked_W=blocked, mirror_absorbed_W=mirrors, detected_W=detected,
                current_A=detected*path[-1]["responsivity_A_W"], centroid_m=centroid,
                transmitted_W=transmitted, balance_error_W=incident-escaped-mirrors-blocked-detected-transmitted)
