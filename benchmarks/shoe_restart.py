"""Synthetic cooling. Restart each implicit segment from its accepted state."""
import json

import numpy as np

from os_physics import solve, solid
from .cut_shoe import case
from .shoe_ode import reference


def coupon(nx=2, ny=2, nz=1, gap_m=5.15e-6):
    data = case(ny, 1)
    data["parts"]["bar"]["shape"] = [nx, ny, nz]
    data["anchors"]["shoe"]["stop"]["gap_m"] = gap_m
    # Build the assembly without requiring a converged coupled coarse step.
    feedback = data["thermal"]["stop_feedback"]
    slope = feedback["slope_W_m2K_Pa"]
    feedback["slope_W_m2K_Pa"] = 0.
    model = solve(data)["case"]
    model["stop_feedback"]["slope_W_m2K_Pa"] = slope
    xyz = np.asarray(model["structure"]["nodes_m"])
    node, = np.flatnonzero(np.all(xyz == [.02, .005, 0.], axis=1))
    return model, int(node)


def restart(model, node, steps, seed_Pa=0., depth=0):
    """For this autonomous coupon only. Bisect failed and sign-changing steps."""
    if type(steps) is not int or steps < 1 or type(depth) is not int or depth < 0:
        raise ValueError("positive steps and nonnegative depth required")
    mesh = model["structure"]
    gap = mesh["stops"][0]["gap_m"]
    stiffness = mesh["stops"][0]["stiffness_N_m3"]
    initial = model["initial_K"]
    state = solid.solve(**mesh, delta_K=np.array(initial)-300.)
    pressure = stiffness*(state["displacement_m"][node][0]-gap)
    rows, rejected, switches = [], [], []
    report = dict(steps=steps, depth=depth, seed_Pa=seed_Pa, initial_Pa=float(pressure),
                  accepted=rows, rejected=rejected, brackets_s=switches, complete=False)

    def advance(left, right, temp, previous, remaining):
        request = dict(model, times_s=[0., right-left], initial_K=temp,
                       stop_feedback=dict(model["stop_feedback"], initial_Pa=seed_Pa))
        try:
            fields = solve(request)
        except RuntimeError as exc:
            rejected.append(dict(span_s=[left, right], unresolved=str(exc)))
            if not remaining:
                return None
        else:
            r = fields["intervals"][0]["stop_feedback"]
            p = r["signed_pressure_Pa"][r["nodes"].index(node)]
            crossed = (p > 0) != (previous > 0)
            if not crossed or not remaining:
                rows.append(dict(end_s=right, pressure_Pa=p, heat_J=r["heat_J"],
                                 compression_N=r["compression_N"]))
                if crossed:
                    switches.append([left, right])
                return fields["temperature_K"], p
            rejected.append(dict(span_s=[left, right], crossing_Pa=p))
        middle = (left+right)/2
        first = advance(left, middle, temp, previous, remaining-1)
        if first is None:
            return None
        return advance(middle, right, *first, remaining-1)

    for i in range(steps):
        result = advance(i/steps, (i+1)/steps, initial, pressure, depth)
        if result is None:
            return report
        initial, pressure = result
    report.update(complete=True, heat_J=sum(r["heat_J"] for r in rows),
                  temperature_K=initial)
    return report


def compare(shape, counts=(2, 4, 8), depth=3):
    try:
        model, node = coupon(*shape)
        ref = reference(model["structure"], gap_m=5.15e-6, watch=node)
    except (RuntimeError, ValueError) as exc:
        return dict(shape=shape, unresolved=str(exc))
    return dict(shape=shape, reference=ref,
                trials=[restart(model, node, n, depth=depth) for n in counts])


if __name__ == "__main__":
    for shape in [(2, 2, 1), (4, 2, 1), (2, 4, 1), (2, 2, 2), (4, 4, 2)]:
        print(json.dumps(compare(shape)), flush=True)
