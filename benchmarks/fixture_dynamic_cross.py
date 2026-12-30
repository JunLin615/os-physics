"""Cross dynamic fixture time refinement with an independent spatial change."""
import argparse
import json

import numpy as np

from .fixture_live import study, transient


AXES = ("thermal_plane", "thermal_layers", "mechanical_plane", "mechanical_layers")


def summarize(run):
    """Keep incomplete histories. Separate initial offset, drift and interpolation."""
    if "unresolved" in run:
        return run
    rows = run["history"]
    start = rows[0]["tilt_nrad"]
    avg = run["dynamic_exposure"]["mean_nrad"]
    return dict(**{k: run[k] for k in ("defect", "impulse", "reverse_z") if k in run},
                thermal=run["thermal"], mechanical=run["mechanical"], steps=run["steps"],
                initial_nrad=start, mean_nrad=avg, drift_nrad=avg-start,
                final_drift_nrad=rows[-1]["tilt_nrad"]-start,
                trapezoid_minus_velocity_nrad=run["mean_nrad"]-avg,
                switches=sum(x["dynamic"]["switched"] for x in rows[1:]),
                excursions=sum(x["dynamic"]["interior_excursions"] for x in rows[1:]),
                max_stop_difference_N=max(abs(x["dynamic"]["stop_N"]-x["reaction_N"])
                                          for x in rows[1:]),
                residual_N=max(x["dynamic"]["residual_N"] for x in rows[1:]),
                residual_W=max(x["residual_W"] for x in rows[1:]))


def compare(coarse, fine):
    """Signed fine-minus-coarse changes with common physical window."""
    return {key: fine[key]-coarse[key] for key in coarse if key.endswith("_nrad")}


def cross(axis, *, counts=(1, 1, 1, 1), steps=1, duration_s=6.e-6, reverse_z=False,
          mass="consistent", density=2700., alpha_per_s=0., beta_s=0., max_iterations=12,
          cut_order=None, impulse_depth=None, defect_tolerance_N=None, limit_nrad=None):
    """Re-equilibrate the same synthetic heater and bath at each spatial setting."""
    if limit_nrad is not None and not np.isfinite(limit_nrad):
        raise ValueError("expected a finite signed angle limit")
    if (axis not in (*AXES, "orientation") or len(counts) != 4
            or any(type(n) is not int or n < 1 for n in (*counts, steps))):
        raise ValueError("expected a fixture axis, four mesh counts and positive steps")
    result = dict(axis=axis, counts=counts, steps=steps, duration_s=duration_s,
                  reverse_z=reverse_z, mass=mass, density_kg_m3=density,
                  alpha_per_s=alpha_per_s, beta_s=beta_s, max_iterations=max_iterations,
                  cut_order=cut_order, impulse_depth=impulse_depth,
                  defect_tolerance_N=defect_tolerance_N, limit_nrad=limit_nrad)
    rows = result["rows"] = {}
    for level, factor in (("base", 1), ("space", 2)):
        size = list(counts)
        flip = reverse_z
        if axis == "orientation":
            flip = reverse_z if factor == 1 else not reverse_z
        else:
            size[AXES.index(axis)] *= factor
        p, n = size[:2]
        run = study("P1", *size, trilinear=True, include_temperature=True, heater_W=1.e-5,
                    reverse_z=flip, cut_order=cut_order,
                    initial_delta_K=np.full((10*p+1)*(2*p+1)*(n+1), .1))
        for label, number in zip((level, "time" if factor == 1 else "both"), (steps, 2*steps)):
            if "unresolved" in run:
                rows[label] = dict(unresolved=run["unresolved"], steps=number, source=run)
                continue
            rows[label] = summarize(transient(run, number, duration_s, mass=mass, density=density,
                                              alpha_per_s=alpha_per_s, beta_s=beta_s,
                                              max_iterations=max_iterations,
                                              impulse_depth=impulse_depth,
                                              defect_tolerance_N=defect_tolerance_N))
    if any("unresolved" in r for r in rows.values()):
        result["unresolved"] = "incomplete space-time comparison"
        return result
    if limit_nrad is not None:
        margins = {name: item["mean_nrad"]-limit_nrad for name, item in rows.items()}
        result["signed_margin_nrad"] = margins
        result["sample_comparison"] = ("above" if min(margins.values()) > 0 else
                                       "below" if max(margins.values()) < 0 else "unresolved")
    changes = result["changes"] = {}
    other = "time_after_flip" if axis == "orientation" else "time_at_fine_space"
    for key, a, b in (("time", "base", "time"), ("space", "base", "space"),
                      (other, "space", "both"), ("space_at_fine_time", "time", "both")):
        changes[key] = compare(rows[a], rows[b])
    changes["interaction"] = compare(changes["time"], changes[other])
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("axis", choices=(*AXES, "orientation"))
    parser.add_argument("--counts", type=int, nargs=4, default=(1, 1, 1, 1))
    parser.add_argument("--steps", type=int, default=1)
    parser.add_argument("--duration-s", type=float, default=6.e-6)
    parser.add_argument("--reverse-z", action="store_true")
    parser.add_argument("--mass", choices=("lumped", "consistent"), default="consistent")
    parser.add_argument("--density", type=float, default=2700.)
    parser.add_argument("--alpha-per-s", type=float, default=0.)
    parser.add_argument("--beta-s", type=float, default=0.)
    parser.add_argument("--limit-nrad", type=float)
    parser.add_argument("--cut-order", type=int)
    parser.add_argument("--impulse-depth", type=int)
    parser.add_argument("--defect-tolerance-N", type=float)
    print(json.dumps(cross(**vars(parser.parse_args())), allow_nan=False))
