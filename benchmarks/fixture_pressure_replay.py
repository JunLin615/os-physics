"""Replay mechanical motion with only the pressure-dependent thermal return held fixed."""
import argparse
import json

import numpy as np

from benchmarks.fixture_dynamic import advance, exposure
from benchmarks.fixture_live import start_motion
from benchmarks.fixture_layer_split import _effect
from benchmarks.fixture_patch_pulse import compare, redistribute, study
from benchmarks.fixture_transfer import GAP, SIZE, _mechanical, basis, mesh


def replay(run, fields, dt, density, alpha, beta, bath=299.98, *, observe=None, motion=None):
    """Advance live mechanical contact on prescribed thermal snapshots."""
    solid = run["mechanical"]
    coords = np.asarray(mesh(solid, SIZE, "bench")["nodes_m"])
    transfer = basis(coords, run["thermal"], "P1")
    settings = dict(plane=solid[0]//10, layers=solid[2], gap_nm=GAP)
    initial, previous = {}, None

    def trial(frame):
        nonlocal previous
        previous, u, _ = advance(initial, previous, frame, density, dt,
                                 alpha_per_s=alpha, beta_s=beta)
        if observe is not None:
            observe(initial, frame, previous[0])
        if motion is not None:
            motion.append(previous[:3])
        return u

    rows = []
    for i, temp in enumerate(fields):
        angle = _mechanical("P1", transfer @ (temp-(300.-bath)), settings, run["depth"],
                            trilinear=True, reverse_z=run["reverse_z"],
                            linearization=initial if i == 0 else None, step=trial if i else None,
                            cut_order=run.get("cut_order"), tolerance_N=run.get("tolerance_N", 1.e-11))
        if i == 0:
            previous = start_motion(initial, run)
            if observe is not None:
                observe(initial, None, previous[0])
            if motion is not None:
                motion.append(previous[:3])
        speed = np.zeros_like(initial["initial"])
        speed[initial["free"]] = previous[1]
        a, b = speed[initial["probe_dofs"]]
        rows.append(dict(time_s=i*dt, tilt_nrad=angle, tilt_rate_nrad_s=(a-b)*1e9/.008))
    return rows


def delta(x, y):
    keys = ("tilt_nrad", "tilt_rate_nrad_s")
    return [dict(time_s=a["time_s"], **{k: a[k]-b[k] for k in keys})
            for a, b in zip(x, y, strict=True)]


def subdivide(initial, fields, count):
    """Retain every endpoint exactly and linearly interpolate thermal nodes."""
    if type(count) is not int or count < 1:
        raise ValueError("positive subdivision count required")
    yield initial
    left = initial
    for right in fields:
        for i in range(1, count):
            yield left+(right-left)*(i/count)
        yield right
        left = right


def measure(run, pulse, substeps, depth, gate, alpha, beta, subdivisions=(), tolerance_K=1.e-9):
    if type(substeps) is not int or substeps < 1:
        raise ValueError("require positive steps per pulse")
    if any(type(n) is not int or n < 1 for n in subdivisions) or len(set(subdivisions)) != len(subdivisions):
        raise ValueError("use distinct positive subdivision counts")
    if "unresolved" in run:
        return dict(unresolved=run["unresolved"], stage="initial")
    control = {}
    steps, dt = 2*substeps, 6.e-6/(2*substeps)
    row = compare(run, pulse, steps, 6.e-6, pulse_steps=substeps, control=control,
                  mass="consistent", density=2700., heat_space_order=4, front_depth=depth,
                  alpha_per_s=alpha, beta_s=beta, tolerance_K=tolerance_K)
    if "unresolved" in row:
        return row
    try:
        full, fixed = (replay(run, [control["initial"], *control[key]], dt, 2700., alpha, beta)
                       for key in ("full", "fixed"))
    except ArithmeticError as exc:
        return dict(unresolved=str(exc))
    traces = dict(full=delta(control["perturbed"], control["baseline"]),
                  fixed=delta(fixed, control["baseline"]), feedback=delta(full, fixed),
                  replay_error=delta(control["perturbed"], full))
    for count in subdivisions:
        try:
            base, changed = (replay(run, subdivide(control["initial"], control[k], count),
                                    dt/count, 2700., alpha, beta) for k in ("base", "full"))
        except ArithmeticError as exc:
            return dict(unresolved=str(exc), failed_subdivision=count)
        traces[f"mechanical_x{count}"] = delta(changed, base)
    accepted = [r for key in ("baseline", "perturbed") for r in control[key][1:]]
    stopping = dict(max_update_K=max(r["last_update_K"] for r in accepted),
                    max_residual_W=max(r["residual_W"] for r in accepted),
                    max_residual_N=max(r["dynamic"]["residual_N"] for r in accepted),
                    iterations=sum(r["iterations"] for r in accepted),
                    updates=sum(r["dynamic"]["updates"] for r in accepted))
    if "initial_contact" in control["baseline"][0]:
        stopping["initial_contact"] = control["baseline"][0]["initial_contact"]
    return dict(traces=traces, stopping=stopping, window={k: exposure(v, *gate) for k, v in traces.items()},
                max_thermal_closure_K=max(r["closure_K"] for r in row["history"]))


def envelopes(report, gate, error_nrad=0.):
    """Use one opening and duration for both layer counts and each contrast."""
    if "unresolved" in report:
        return dict(unresolved=report["unresolved"])
    if not 0 <= error_nrad < np.inf:
        raise ValueError("finite nonnegative margin required")
    a, b = (r["traces"] for r in report["rows"])
    return {key: _effect(dict(base=a[key], space=b[key]), "space_at_coarse_time",
                         gate, error_nrad) for key in a}


def check(substeps=2, depth=3, gate=(5e-7, 1.5e-6), alpha=635.18, beta=1.02558e-6, subdivisions=(),
          tolerance_N=1.e-11, tolerance_K=1.e-9, initial_tolerance_N=None, dynamic_tolerance_N=None):
    if initial_tolerance_N is None:
        initial_tolerance_N = tolerance_N
    if dynamic_tolerance_N is None:
        dynamic_tolerance_N = tolerance_N
    if not all(0 < v < np.inf for v in (initial_tolerance_N, dynamic_tolerance_N)):
        raise ValueError("positive finite static and dynamic force tolerances required")
    rows = []
    for layers in (1, 2):
        pulse = redistribute((20, 4, layers), 1e-7)
        run = study("P1", 2, layers, 1, 2, trilinear=True, heater_W=1.e-5,
                    include_temperature=True, initial_delta_K=np.full(len(pulse), .1), cut_order=12,
                    tolerance_N=tolerance_N)
        run.update(tolerance_N=initial_tolerance_N, dynamic_tolerance_N=dynamic_tolerance_N)
        row = measure(run, pulse, substeps, depth, gate, alpha, beta, subdivisions, tolerance_K)
        rows.append(dict(thermal_layers=layers, **row))
    out = dict(substeps=substeps, depth=depth, gate_s=gate, alpha_per_s=alpha, beta_s=beta, rows=rows,
               tolerance_N=tolerance_N, tolerance_K=tolerance_K,
               initial_tolerance_N=initial_tolerance_N, dynamic_tolerance_N=dynamic_tolerance_N)
    if any("unresolved" in r for r in rows):
        return dict(out, unresolved="incomplete layer comparison")
    a, b = (r["traces"] for r in rows)
    return dict(out, layer_difference={k: exposure(delta(b[k], a[k]), *gate) for k in a})


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--substeps", type=int, default=2)
    p.add_argument("--subdivisions", type=int, nargs="+", default=[])
    p.add_argument("--tolerance-N", type=float, default=1.e-11)
    p.add_argument("--initial-tolerance-N", type=float)
    p.add_argument("--dynamic-tolerance-N", type=float)
    p.add_argument("--tolerance-K", type=float, default=1.e-9)
    p.add_argument("--depth", type=int, default=3)
    p.add_argument("--gate", nargs=2, type=float, default=[5e-7, 1.5e-6])
    p.add_argument("--alpha", type=float, default=635.18)
    p.add_argument("--beta", type=float, default=1.02558e-6)
    p.add_argument("--clock", type=float, nargs=4, help="start min/max and width min/max in seconds")
    p.add_argument("--margin-nrad", type=float, default=0.)
    args = vars(p.parse_args())
    clock, margin = args.pop("clock"), args.pop("margin_nrad")
    out = check(**args)
    if clock is not None:
        out.update(clock_s=clock, margin_nrad=margin, envelopes=envelopes(out, clock, margin))
    print(json.dumps(out, allow_nan=False))
