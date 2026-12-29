"""Synthetic heated pad comparison at a common exposure and cooldown time."""
import argparse
import json
import math

import numpy as np
from os_physics import solve, planes
if __package__:
    from .mounted import build
else:
    from mounted import build


def pulse(pad, n, count, watts=.5, *, layers=None, extra_x_m=()):
    if count < 4 or count % 4:
        raise ValueError("use a multiple of four intervals per leg")
    model = build(n, pad, watts, layers=layers, extra_x_m=extra_x_m)
    model["metadata"].update(layers=n if layers is None else layers, extra_x_m=list(extra_x_m))
    cold, hot, _ = model["steps"]
    model["metadata"].pop("increments")
    model["metadata"]["intervals_per_leg"] = count
    model.update(steps=[cold]+[hot]*count+[cold]*count, relaxation=1.)
    # One second of preload precedes the optical clock.
    model["thermal"].update(times_s=[0.]+[1.+40*i/count for i in range(2*count+1)],
                            initial_K=[300.]*len(model["structure"]["nodes_m"]),
                            capacity_J_m3K=[2.e6])
    return model


def exposure(samples):
    """Uniform-time trapezoidal average including both shutter endpoints."""
    values = np.asarray(samples)
    return float((values[1:]+values[:-1]).mean()/2)


def fill_summary(history):
    entries = [step for h in history for step in h["newton_fill"]]
    sizes = [entry["lower_nnz"] + entry["upper_nnz"] for entry in entries]
    return dict(peak_lu_nnz=max(sizes, default=0), cumulative_lu_nnz=sum(sizes),
                max_fill_ratio=max((size / entry["tangent_nnz"]
                                    for size, entry in zip(sizes, entries)), default=None))


def compare(model):
    result = solve(model)
    history = result["history"]
    x = np.array(model["structure"]["nodes_m"])
    ids = np.flatnonzero((x[:,2] == .005) &
                         (np.abs(x[:,:2] - .01*np.rint(x[:,:2]/.01)).max(axis=1) < 1e-12))
    if len(ids) != 15:
        raise ValueError("check common gauge coverage")
    ids = ids[np.lexsort((x[ids,0], x[ids,1]))]
    def points(step):
        return np.asarray(step["structure"]["deformed_m"])[ids]
    baseline = points(history[0])
    angles = []
    readings = []
    for step in history:
        row = planes.solve(source="synthetic pulse", frame="bench", points_m=baseline,
                           displacement_m=points(step)-baseline, baseline_m=.02,
                           near=dict(indices=[0,1,5,6,10,11], probe=6),
                           far=dict(indices=[3,4,8,9,13,14], probe=8))
        readings.append(row)
        r = row["datum"]["rotation"]
        angles.append(math.atan2(r[0][2], r[2][2]))
    n = model["metadata"]["intervals_per_leg"]
    window = np.array(angles[3*n//4:n+1])
    mean = exposure(window)
    # Decimation changes only quadrature, preserving every solver step.
    decimated = exposure(window[::2]) if n % 8 == 0 else None
    samples = readings[3*n//4:n+1]
    sensor = {key: exposure([row[key] for row in samples])
              for key in ("common_rad", "local_rad", "residual_rad", "reading_rad")}
    sensor.update(end_rad=readings[n]["reading_rad"], cooldown_rad=readings[-1]["reading_rad"],
                  alternate_samples_rad=exposure([row["reading_rad"] for row in samples[::2]])
                  if n % 8 == 0 else None)
    for side in ("near", "far"):
        sensor[side+"_pv_m"] = max(row[side]["sag_pv_m"] for row in samples)
    # Mark every x interval that changes contact state on any shutter row.
    marks, band = set(), set()
    for step in history[3*n//4:n+1]:
        lines = {}
        for (u, v, _), state in zip(result["sample_m"], step["state"]):
            lines.setdefault(v, {})[u] = state
        for line in lines.values():
            axis = sorted(line)
            for a, b in zip(axis, axis[1:]):
                if line[a] != line[b]:
                    marks.add((a+b)/2)
                if "slip" in (line[a], line[b]):
                    band.add((a+b)/2)
    cost = fill_summary(history) if model.get("report_fill") else {}
    return dict(**model["metadata"], **cost, exposure_rad=mean, alternate_samples_rad=decimated,
                planes=sensor, front_m=sorted(marks), slip_band_m=sorted(band),
                dofs=history[n]["structure"]["dofs"],
                end_rad=angles[n],
                cooldown_rad=angles[-1], hot_peak_K=max(history[n]["temperature_K"]),
                cooldown_peak_K=max(history[-1]["temperature_K"]),
                input_J=sum(h["input_J"] for h in history),
                worst_balance_J=max(abs(h["imbalance_J"]) for h in history),
                thermal_solves=sum(len(h["iterations"]) for h in history),
                newton_lu=sum(sum(h["iterations"]) for h in history))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", choices=["inner","outer"])
    parser.add_argument("--study", action="store_true", help="refine contact and thickness separately")
    parser.add_argument("--fill", action="store_true", help="count explicit Newton factor entries")
    parser.add_argument("--n", type=int, default=2)
    parser.add_argument("--count", type=int, default=8)
    parser.add_argument("--layers", type=int)
    parser.add_argument("--extra-x-m", nargs="*", type=float, default=[])
    args = parser.parse_args()
    def model(*values, **settings):
        case = pulse(*values, **settings)
        if args.fill:
            case["report_fill"] = True
        return case
    if args.emit:
        print(json.dumps(model(args.emit, args.n, args.count, layers=args.layers,
                               extra_x_m=args.extra_x_m)))
    elif args.study:
        for pad in ("inner", "outer"):
            base = compare(model(pad, args.n, args.count))
            print(json.dumps(dict(base, study="base")), flush=True)
            for label, options in (("thickness", dict(layers=2*args.n)),
                                   ("front", dict(extra_x_m=base["front_m"])),
                                   ("slip", dict(extra_x_m=base["slip_band_m"]))):
                if label == "slip" and base["front_m"] == base["slip_band_m"]:
                    continue
                if options.get("extra_x_m") == []:
                    continue
                print(json.dumps(dict(compare(model(pad, args.n, args.count, **options)),
                                      study=label), allow_nan=False), flush=True)
    else:
        for n, count in ((1,8),(1,16),(2,8),(2,16),(2,32),(3,16),(4,16)):
            for pad in ("inner","outer"):
                print(json.dumps(compare(model(pad,n,count)), allow_nan=False), flush=True)
