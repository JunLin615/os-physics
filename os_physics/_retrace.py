"""Reproject fixed parallel rays onto moving contact faces at each saved stage."""
import numpy as np

from . import solve as model
from .ray_monitor import _hit


def solve(case, surfaces, background, *, directions, upstream_m, tolerance_W, max_iterations=20,
          relaxation=1., absorption=None, stacks=None, blades=None):
    beams = case["metadata"].get("beams", {})
    if not beams or not isinstance(directions, dict) or set(directions) != set(beams):
        raise ValueError("give one direction per registered beam")
    if (any(type(x) not in (int, float) or not np.isfinite(x) or x <= 0
            for x in (upstream_m, tolerance_W, relaxation)) or relaxation > 1 or
            type(max_iterations) is not int or max_iterations < 1):
        raise ValueError("use positive upstream_m, tolerance_W and iterations, relaxation in (0,1]")
    laws = {} if absorption is None else absorption
    if not isinstance(laws, dict) or laws.keys()-beams.keys():
        raise ValueError("name registered beams for absorption")
    stacks = {} if stacks is None else stacks
    if not isinstance(stacks, dict) or stacks.keys()-beams.keys() or stacks.keys() & laws.keys():
        raise ValueError("choose one absorption law or stack per registered beam")
    blades = {} if blades is None else blades
    if not isinstance(blades, dict) or blades.keys()-beams.keys():
        raise ValueError("name registered beams for blades")
    for name, group in blades.items():
        seen = {tuple(beams[name]["face"])}
        if not group:
            raise ValueError("provide at least one blade")
        for blade in screens(group):
            if not isinstance(blade, dict) or set(blade) != {"face", "absorptance", "source"}:
                raise ValueError("give blade source, face and absorptance")
            a = blade["absorptance"]
            face = tuple(blade["face"])
            if (not isinstance(blade["source"], str) or not blade["source"].strip()
                    or type(a) not in (int, float) or not 0 <= a <= 1
                    or face not in surfaces or face in seen):
                raise ValueError("give blade source, distinct registered face and absorptance in [0,1]")
            seen.add(face)
    for law in laws.values():
        _validate(**law)
    xyz = np.asarray(case["structure"]["nodes_m"])
    steps = case["steps"]
    baseline = np.asarray(background, float)
    inputs = []
    for name, beam in beams.items():
        d = np.array(directions[name], float)
        if d.shape != (3,) or not np.isfinite(d).all() or not np.isclose(
                np.linalg.norm(d), 1, rtol=0, atol=1e-10):
            raise ValueError("use unit directions in the assembly frame")
        faces = np.asarray(surfaces[tuple(beam["face"])])
        for i, key in enumerate(beam["schedule"]):
            if key is None:
                continue
            calc = beam["calculations"][key]
            initial = np.asarray(calc["mapping"]["nodal_power_W"])
            inputs.append((i, name, faces, d, calc, initial.copy()))
    if not inputs:
        raise ValueError("retrace needs an illuminated stage")
    residuals = []
    for iteration in range(max_iterations):
        power = baseline.copy()
        for i, _, _, _, _, applied in inputs:
            power[i] += applied
        for step, q in zip(steps, power):
            step["extra_power_W"] = q.tolist()
        result = model(case)
        rows = []
        for i, name, faces, d, calc, applied in inputs:
            state = result["history"][i]
            moved = np.asarray(state["structure"]["deformed_m"])
            target, hits = project(xyz, moved, np.asarray(state["temperature_K"]), i, name,
                                   faces, d, calc, upstream_m, laws, stacks,
                                   blades.get(name), surfaces)
            residual = float(np.abs(target-applied).sum())
            rows.append(dict(beam=name, stage=i, hits=hits, applied_W=applied.tolist(),
                             target_W=target.tolist(), residual_W=residual))
            applied += relaxation*(target-applied)
        residuals.append(max(row["residual_W"] for row in rows))
        if residuals[-1] <= tolerance_W:
            for name in sorted(laws.keys() | stacks.keys() | blades.keys()):
                beam = beams[name]
                values = [0.]*len(steps)
                for row in rows:
                    if row["beam"] == name:
                        values[row["stage"]] = sum(row["applied_W"])
                if name in blades:
                    blocked = [0.]*len(steps)
                    for row in rows:
                        if row["beam"] == name:
                            blocked[row["stage"]] = blade_power(row["hits"])
                    beam["blade_target_W"] = blocked
                    if "absorbed_J" in beam:
                        beam["blade_target_J"] = (np.diff(case["thermal"]["times_s"])*blocked).tolist()
                beam["reference_W"] = beam["absorbed_W"]
                beam["absorbed_W"] = values
                if "absorbed_J" in beam:
                    beam["reference_J"] = beam["absorbed_J"]
                    beam["absorbed_J"] = (np.diff(case["thermal"]["times_s"])*values).tolist()
            return result, dict(iterations=iteration+1, maximum_l1_W=residuals, projections=rows)
    raise RuntimeError(f"retrace unresolved after {max_iterations} iterations, residual {residuals[-1]} W")


def _validate(source, temperature_K, relative_absorption):
    grid, ratios = np.asarray(temperature_K, float), np.asarray(relative_absorption, float)
    if (not isinstance(source, str) or not source.strip() or grid.ndim != 1 or grid.size < 2
            or grid.shape != ratios.shape or not np.isfinite([grid, ratios]).all()
            or np.any(grid <= 0) or np.any(np.diff(grid) <= 0) or np.any(ratios < 0)):
        raise ValueError("give absorption source, increasing kelvin and nonnegative ratios")


def screens(group):
    return group if isinstance(group, list) else [group]


def reflection(triangle, d):
    a, b, c = triangle
    n = np.cross(b-a, c-a)
    return d - 2*(d @ n)/(n @ n)*n


def _nearest(group, surfaces, moved, xyz, origin, d, limit=np.inf):
    best = None
    for blade in group:
        screen = np.asarray(surfaces[tuple(blade["face"])])
        hit = _hit(moved, xyz, screen, origin, d, np.eye(3)[:2])
        if hit["status"] == "hit" and hit["distance_m"] <= limit:
            best = blade, screen, hit
            limit = hit["distance_m"]
    return best


def secondary_power(hits):
    return sum(h["secondary"]["target_W"] for h in hits if "secondary" in h)


def blade_power(hits):
    return secondary_power(hits) + sum(hit["target_W"] for hit in hits if "blade" in hit)


def project(xyz, moved, temperatures, i, name, faces, d, calc, upstream_m, laws, stacks,
            blade=None, surfaces=None, *, allow_miss=False):
    target = np.zeros(len(xyz))
    hits = []
    for j, (point, watts) in enumerate(zip(calc["points_m"], calc["power_W"])):
        origin = np.asarray(point)-upstream_m*d
        active = faces
        hit = _hit(moved, xyz, faces, origin, d, np.eye(3)[:2])
        if blade:
            rays = calc["optical"]["beam_input"].get("rays")
            if not rays:
                raise ValueError("blade requires audited incident rays")
            group = screens(blade)
            first = _nearest(group, surfaces, moved, xyz, origin, d, hit.get("distance_m", np.inf))
            if first:
                primary, active, hit = first
                incident = rays[j]["power_W"]
                absorbed = primary["absorptance"]*incident
                outgoing = incident-absorbed
                hit.update(blade=primary["face"], incident_W=incident, reflected_W=outgoing)
                if len(group) > 1 and outgoing:
                    direction = reflection(moved[active[hit["triangle"]]], d)
                    hit["reflected_direction"] = direction.tolist()
                    other = [b for b in group if b is not primary]
                    second = _nearest(other, surfaces, moved, xyz, np.asarray(hit["point_m"]), direction)
                    if second:
                        collector, triangles, bounce = second
                        del bounce["uv_m"]
                        share = outgoing*collector["absorptance"]
                        ids = triangles[bounce["triangle"]]
                        weights = np.maximum(bounce["weights"], 0.)
                        weights /= weights.sum()
                        target[ids] += share*weights
                        bounce.update(blade=collector["face"], incident_W=outgoing, target_W=share,
                                      temperature_K=float(weights @ temperatures[ids]),
                                      reflected_W=outgoing-share)
                        hit["secondary"] = bounce
                if "band" in rays[j]:
                    hit["band"] = rays[j]["band"]
        if allow_miss and hit["status"] == "miss":
            hit.update(reference_W=watts, target_W=0.)
            hits.append(hit)
            continue
        if hit["status"] != "hit":
            raise ValueError(f"retrace missed {name} stage {i} ray {j}, check upstream and footprint")
        del hit["uv_m"]
        hits.append(hit)
        w = np.maximum(hit["weights"], 0.)
        nodes = active[hit["triangle"]]
        w /= w.sum()
        temperature = float(w @ temperatures[nodes])
        hit.update(temperature_K=temperature, reference_W=watts)
        if "blade" in hit:
            watts = absorbed
        elif name in stacks:
            from ._coating import response
            rays = calc["optical"]["beam_input"].get("rays")
            if not rays:
                raise ValueError("stack requires audited incident rays")
            spec = stacks[name]
            if "by_band" in spec:
                band = rays[j].get("band")
                if set(spec) != {"by_band"} or not band or band not in spec["by_band"]:
                    raise ValueError("match each incident ray band to a stack in by_band")
                hit["band"] = band
                spec = spec["by_band"][band]
            hit["stack"] = response(moved[nodes], d, temperature, rays[j]["power_W"], **spec)
            watts = hit["stack"]["absorbed_W"]
        elif name in laws:
            law = laws[name]
            rays = calc["optical"]["beam_input"].get("rays")
            if not rays:
                raise ValueError("absorption requires audited incident rays")
            grid = law["temperature_K"]
            if not grid[0] <= temperature <= grid[-1]:
                raise ValueError(f"{name} ray {j} outside absorption temperature range")
            incident = rays[j]["power_W"]
            watts = float(watts*np.interp(temperature, grid, law["relative_absorption"]))
            if not np.isfinite(watts) or watts > incident:
                raise ValueError("absorption exceeds incident power")
            hit.update(incident_W=incident, outgoing_W=incident-watts)
        hit["target_W"] = watts
        target[nodes] += watts*w
    return target, hits
