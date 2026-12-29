"""Cross mesh and time refinement at a fixed point inside the shoe."""
import json
from math import fsum

import numpy as np

from os_physics import solve
from .shoe_restart import coupon, reference
from .shoe_windows import difference, windows
from .shoe_zeros import point_pressure


def interaction(coarse, fine, coarse_ref, fine_ref):
    """Compare two signed time corrections without pairing contact events."""
    traces = (coarse, fine, coarse_ref, fine_ref)
    changes = {}
    for seq, sign in zip(traces, (1, -1, -1, 1)):
        for left, right in seq:
            changes[left] = changes.get(left, 0) + sign
            changes[right] = changes.get(right, 0) - sign
    level, terms = 0, []
    knots = sorted(changes)
    for a, b in zip(knots, knots[1:]):
        level += changes[a]
        terms.append(level*(b-a))
    return dict(signed_s=fsum(terms), absolute_s=fsum(map(abs, terms)),
                space_s=difference(coarse, fine), reference_space_s=difference(coarse_ref, fine_ref),
                coarse_time_s=difference(coarse, coarse_ref), fine_time_s=difference(fine, fine_ref))


def history(shape, point_m, counts, dense):
    gap = 5.04e-6
    model, _ = coupon(*shape, gap_m=gap)
    times = np.linspace(.25, 1., 3*dense+1)
    ref = reference(model["structure"], gap_m=gap, point_m=point_m, sample_s=times,
                    condensed=True, baths=[(.25, 290.), (1., 305.)], rtol=1e-11)
    weights = np.asarray(ref["weights"])

    def pressure(row):
        return point_pressure(row, ref["vertices"], weights)

    values = list(map(pressure, ref["samples"]))
    target = windows(times, values)
    trials = []
    for n in counts:
        stride = dense//n
        grid = times[::stride]
        sampled = windows(grid, values[::stride])
        row = dict(steps_per_quarter=n, sampled_s=sampled,
                   sampling_difference_s=difference(sampled, target))
        trials.append(row)
        model["stop_feedback"].update(bath_K=[290.]*n+[305.]*(3*n), initial_Pa=0.)
        try:
            run = solve(dict(model, times_s=np.linspace(0., 1., 4*n+1).tolist(),
                             snapshot_indices=[0, 4*n]))
            implicit = windows(grid, [pressure(x["stop_feedback"])
                                      for x in run["intervals"][n-1:]])
            row.update(implicit_s=implicit, integration_difference_s=difference(implicit, sampled))
        except (RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
            row["unresolved"] = str(exc)
    return dict(shape=shape, reference_s=target, trials=trials,
                reference_half_difference_s=difference(target, windows(times[::2], values[::2])))


def study(point_m=(.02, .00489792, .0037), counts=(1, 2, 4, 8), dense=64,
          coarse=(2, 2, 1), fine=(2, 2, 2)):
    if (type(dense) is not int or dense <= 0 or dense % 2 or not counts
            or any(type(n) is not int or n <= 0 or dense % n for n in counts)):
        raise ValueError("use positive steps dividing an even reference count")
    meshes, comparisons = [], []
    for shape in (coarse, fine):
        try:
            meshes.append(history(shape, point_m, counts, dense))
        except (RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
            meshes.append(dict(shape=shape, unresolved=str(exc)))
    a, b = meshes
    if all("reference_s" in mesh for mesh in meshes):
        for x, y in zip(a["trials"], b["trials"], strict=True):
            row = dict(steps_per_quarter=x["steps_per_quarter"])
            for key in ("sampled_s", "implicit_s"):
                if key in x and key in y:
                    row[key] = interaction(x[key], y[key], a["reference_s"], b["reference_s"])
            comparisons.append(row)
    return dict(point_m=point_m, reference_steps_per_quarter=dense,
                meshes=meshes, comparisons=comparisons)


if __name__ == "__main__":
    print(json.dumps(study(), allow_nan=False))
