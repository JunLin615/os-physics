"""Measure thermal and mechanical refinement interaction at fixed stations."""
import argparse
import json

import numpy as np

from .fixture_cross import _contrast
from .fixture_seeds import pair
from .fixture_source import stations


def contrasts(runs, weights):
    """Runs in base, thermal, mechanical, both order. Use discrete weights."""
    if len(runs) != 4:
        raise ValueError("expected four runs in base, thermal, mechanical, both order")
    effects = {
        "thermal": (-1, 1, 0, 0),
        "mechanical": (-1, 0, 1, 0),
        "thermal_at_fine_mechanical": (0, 0, -1, 1),
        "mechanical_at_fine_thermal": (0, -1, 0, 1),
        "interaction": (1, -1, -1, 1),
    }
    result = {}
    for name, signs in effects.items():
        use = [(r, s) for r, s in zip(runs, signs) if s]
        if any("unresolved" in r for r, _ in use):
            result[name] = dict(unresolved="incomplete solve")
            continue
        rows = [dict(tilt_nrad=r["history"][-1]["tilt_nrad"],
                     samples=r["path"]["samples"]) for r, _ in use]
        factors = [s for _, s in use]
        source = sum(s*np.asarray(r["source_delta_K"]) for r, s in use)
        out = result[name] = dict(rms_source_delta_K=float(np.sqrt(weights @ (source**2))))
        if any("unresolved" in p for row in rows for p in row["samples"]):
            out.update(unresolved="incomplete stations",
                       tilt_nrad=sum(s*r["tilt_nrad"] for s, r in zip(factors, rows)))
        else:
            out.update(_contrast(rows, weights, factors))
        if any("unresolved" in r["path"] for r, _ in use):
            out["normal_unresolved"] = "incomplete path"
        else:
            out["mean_normal_Pa"] = sum(s*r["path"]["mean_normal_Pa"] for r, s in use)
    return result


def study(reverse_z=False, plane=2, layers=4, mechanical_plane=1, mechanical_layers=2,
          heater_W=1e-5, max_steps=16, refine_plane=False):
    if not 0 <= heater_W < np.inf or type(refine_plane) is not bool:
        raise ValueError("expected nonnegative finite heater power and boolean refine_plane")
    points, weights = stations()
    rows = {}
    for label, t, m in (("base", 1, 1), ("thermal", 2, 1), ("mechanical", 1, 2),
                        ("both", 2, 2)):
        p = mechanical_plane*m if refine_plane else mechanical_plane
        n = mechanical_layers if refine_plane else mechanical_layers*m
        rows[label] = pair(p, n, reverse_z, thermal_plane=plane*t, thermal_layers=layers*t,
                           heater_W=heater_W, probes=points, max_steps=max_steps)
    result = dict(requested_W=heater_W, points_m=points.tolist(),
                  normalized_weights=weights.tolist(), rows=rows)
    for start in ("uniform", "gradient"):
        result[start] = contrasts([row[start] for row in rows.values()], weights)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("plane", "layers", "mechanical-plane", "mechanical-layers", "max-steps"):
        parser.add_argument("--"+name, type=int, default=argparse.SUPPRESS)
    parser.add_argument("--heater-W", type=float, default=argparse.SUPPRESS)
    parser.add_argument("--reverse-z", action="store_true")
    parser.add_argument("--refine-plane", action="store_true")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
