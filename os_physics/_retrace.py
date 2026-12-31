"""Reproject fixed parallel rays onto moving contact faces at each saved stage."""
import numpy as np

from . import solve as model
from .ray_monitor import _hit


def solve(case, surfaces, background, *, directions, upstream_m, tolerance_W, max_iterations=20,
          relaxation=1.):
    beams = case["metadata"].get("beams", {})
    if not beams or not isinstance(directions, dict) or set(directions) != set(beams):
        raise ValueError("give one direction per registered beam")
    if (any(type(x) not in (int, float) or not np.isfinite(x) or x <= 0
            for x in (upstream_m, tolerance_W, relaxation)) or relaxation > 1 or
            type(max_iterations) is not int or max_iterations < 1):
        raise ValueError("use positive upstream_m, tolerance_W and iterations, relaxation in (0,1]")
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
            moved = np.asarray(result["history"][i]["structure"]["deformed_m"])
            target = np.zeros(len(xyz))
            hits = []
            for j, (point, watts) in enumerate(zip(calc["points_m"], calc["power_W"])):
                hit = _hit(moved, xyz, faces, np.asarray(point)-upstream_m*d, d, np.eye(3)[:2])
                if hit["status"] != "hit":
                    raise ValueError(f"retrace missed {name} stage {i} ray {j}, check upstream and footprint")
                del hit["uv_m"]
                hits.append(hit)
                w = np.maximum(hit["weights"], 0.)
                target[faces[hit["triangle"]]] += watts*w/w.sum()
            residual = float(np.abs(target-applied).sum())
            rows.append(dict(beam=name, stage=i, hits=hits, applied_W=applied.tolist(),
                             target_W=target.tolist(), residual_W=residual))
            applied += relaxation*(target-applied)
        residuals.append(max(row["residual_W"] for row in rows))
        if residuals[-1] <= tolerance_W:
            return result, dict(iterations=iteration+1, maximum_l1_W=residuals, projections=rows)
    raise RuntimeError(f"retrace unresolved after {max_iterations} iterations, residual {residuals[-1]} W")
