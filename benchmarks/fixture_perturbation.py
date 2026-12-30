"""Separate mechanical feedback from propagation of a local heat perturbation."""
import argparse
import json

import numpy as np
from scipy.sparse.linalg import splu

from .fixture_live import study, transient


def compare(run, pulse_J, steps, duration_s, *, pulse_steps=1, angle_trace=None, control=None, **settings):
    """Repeat with a signed initial rectangular pulse, keeping the original contact path as control."""
    baseline, perturbed = [], []
    a = transient(run, steps, duration_s, thermal_trace=baseline, **settings)
    b = transient(run, steps, duration_s, thermal_trace=perturbed,
                  first_pulse_J=pulse_J, pulse_steps=pulse_steps, **settings)
    if "unresolved" in a or "unresolved" in b:
        return dict(unresolved="incomplete coupled paths", baseline=a, perturbed=b)
    if angle_trace is not None:
        for left, right in zip(a["history"], b["history"], strict=True):
            angle_trace.append(dict(time_s=left["time_s"],
                                    tilt_nrad=right["tilt_nrad"]-left["tilt_nrad"],
                                    tilt_rate_nrad_s=right["tilt_rate_nrad_s"]-left["tilt_rate_nrad_s"]))
    dt = duration_s/steps
    if control is not None:
        control.update(baseline=a["history"], perturbed=b["history"],
                       initial=baseline[0]["start"], fixed=[], full=[], base=[])
    frozen = np.zeros_like(baseline[0]["start"])
    feedback = frozen.copy()
    rows = []
    for i, (x, y) in enumerate(zip(baseline, perturbed, strict=True), 1):
        # Subtract the two heat equations, moving only the change of
        # pressure-dependent operators to the right of the baseline system.
        returned = (x["old"]-y["old"]) @ y["start"]+(x["robin"]-y["robin"]) @ y["end"]
        ids = x["free"]
        solve = splu((x["system"]+x["robin"])[ids][:, ids].tocsc()).solve
        history = x["rate"]-x["old"]
        source = np.asarray(pulse_J)/(dt*pulse_steps) if i <= pulse_steps else 0.
        frozen[ids] = solve((history @ frozen+source)[ids])
        feedback[ids] = solve((history @ feedback+returned)[ids])
        if control is not None:
            control["fixed"].append(x["end"]+frozen)
            control["full"].append(y["end"])
            control["base"].append(x["end"])
        observed = x["observe"]
        computed_change = y["end"]-x["end"]
        left, right = a["history"][i], b["history"][i]
        rows.append(dict(step=i, reaction_change_N=right["reaction_N"]-left["reaction_N"],
                         tilt_change_nrad=right["tilt_nrad"]-left["tilt_nrad"],
                         pressure_return_J=(dt*returned).tolist(),
                         front_paths=[{key: item[key].tolist() for key in ("start_nm", "end_nm", "rate_nm_s")}
                                      for item in (x, y)],
                         station_change_K=(observed @ computed_change).tolist(),
                         fixed_path_K=(observed @ frozen).tolist(),
                         pressure_feedback_K=(observed @ feedback).tolist(),
                         closure_K=float(np.max(abs(computed_change-frozen-feedback))),
                         residual_W=[left["residual_W"], right["residual_W"]]))
    return dict(first_pulse_J=np.asarray(pulse_J).tolist(), duration_s=duration_s,
                pulse_steps=pulse_steps, history=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--node", type=int, default=21)
    p.add_argument("--energy", nargs="+", type=float, default=[-1.e-7, 1.e-7])
    p.add_argument("--depth", type=int, default=4)
    p.add_argument("--return-node", type=int, help="withdraw equal energy here")
    p.add_argument("--substeps", type=int, default=1, help="steps per 3 microseconds")
    args = p.parse_args()
    run = study("P1", trilinear=True, include_temperature=True, heater_W=1.e-5,
                initial_delta_K=np.full(66, .1), cut_order=12)
    if "unresolved" in run:
        print(json.dumps(run, allow_nan=False))
    else:
        if not 0 <= args.node < len(run["thermal_delta_K"]):
            p.error("node outside grid")
        if args.return_node is not None and (args.return_node == args.node or
                                             not 0 <= args.return_node < len(run["thermal_delta_K"])):
            p.error("choose a distinct return node on the grid")
        for mass in ("lumped", "consistent"):
            for energy in args.energy:
                pulse = np.zeros_like(run["thermal_delta_K"])
                pulse[args.node] = energy
                if args.return_node is not None:
                    pulse[args.return_node] = -energy
                result = compare(run, pulse, 2*args.substeps, 6.e-6, pulse_steps=args.substeps,
                                 mass=mass, density=2700.,
                                 heat_space_order=4, front_depth=args.depth)
                print(json.dumps(dict(result, mass=mass, depth=args.depth), allow_nan=False))
