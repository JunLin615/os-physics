"""Reproject fixed parallel rays onto moving contact faces at each saved stage."""
import numpy as np

from . import solve as model
from .ray_monitor import _hit


def solve(case, surfaces, background, *, directions, upstream_m, tolerance_W, max_iterations=20,
          relaxation=1., absorption=None, stacks=None):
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
                                   faces, d, calc, upstream_m, laws, stacks)
            residual = float(np.abs(target-applied).sum())
            rows.append(dict(beam=name, stage=i, hits=hits, applied_W=applied.tolist(),
                             target_W=target.tolist(), residual_W=residual))
            applied += relaxation*(target-applied)
        residuals.append(max(row["residual_W"] for row in rows))
        if residuals[-1] <= tolerance_W:
            for name in sorted(laws.keys() | stacks.keys()):
                beam = beams[name]
                values = [0.]*len(steps)
                for row in rows:
                    if row["beam"] == name:
                        values[row["stage"]] = sum(row["applied_W"])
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


def project(xyz, moved, temperatures, i, name, faces, d, calc, upstream_m, laws, stacks):
    target = np.zeros(len(xyz))
    hits = []
    for j, (point, watts) in enumerate(zip(calc["points_m"], calc["power_W"])):
        hit = _hit(moved, xyz, faces, np.asarray(point)-upstream_m*d, d, np.eye(3)[:2])
        if hit["status"] != "hit":
            raise ValueError(f"retrace missed {name} stage {i} ray {j}, check upstream and footprint")
        del hit["uv_m"]
        hits.append(hit)
        w = np.maximum(hit["weights"], 0.)
        nodes = faces[hit["triangle"]]
        w /= w.sum()
        temperature = float(w @ temperatures[nodes])
        hit.update(temperature_K=temperature, reference_W=watts)
        if name in stacks:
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
