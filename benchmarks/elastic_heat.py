"""Separate friction integration from thermal stepping on a fixed octagon."""
import argparse
import json
from math import exp

import numpy as np
from scipy.integrate import quad
from os_physics import solve

if __package__:
    from .elastic_orbit import elastic
    from .friction_orbit import straight
else:
    from elastic_orbit import elastic
    from friction_orbit import straight


def heated(parts, share=.5):
    if type(parts) is not int or parts < 1:
        raise ValueError("parts must be a positive integer per edge")
    model = elastic(8)
    vertices = np.array([step["support_m"][0] for step in model["steps"]])
    points = [vertices[0]]
    for a, b in zip(vertices, vertices[1:]):
        points.extend(np.linspace(a, b, parts+1)[1:])
    model["steps"] = [dict(support_m=[p.tolist()]) for p in points]
    model["metadata"] = dict(source="synthetic elastic octagon", parts_per_edge=parts)
    model.update(friction_heat_to_faces=[share], relaxation=1., tolerance_K=1e-11)
    model["thermal"] = dict(reference_K=300., initial_K=[300.]*6, capacity_J_m3K=[1.2e6],
                            conductivity_W_mK=[10.], fixed_K={str(i): 300. for i in range(1, 6)},
                            times_s=[0.] + np.linspace(1., 2., len(points)).tolist(),
                            nodal_power_W=[0.]*6)
    return model


def reference(points, share):
    # Center reaches 2 N at 6 um. Fixed rim reaches 4 N at 3 um,
    # so its initial seating already dissipates 4 N times 3 um.
    center = points[0]
    rim = center/2
    center_work, rim_work = 0., 12e-6
    continuous = discrete = 0.
    dt = 1/(len(points)-1)
    displacement = [center/2]
    anchors = [center-points[0]]
    for motion, end in zip(np.diff(points, axis=0), points[1:]):
        # Integrate exp(-(1-s)*dt) dW(s) by parts with W(0)=0.
        def weighted(s):
            return exp((s-1)*dt)*2*straight(center, s*motion, 6e-6)[1]

        integral = quad(weighted, 0., 1., epsabs=1e-16)[0]
        center, travel = straight(center, motion, 6e-6)
        rim, outside = straight(rim, motion, 3e-6)
        displacement.append(center/2)
        anchors.append(center-end)
        center_work += 2*travel
        rim_work += 4*outside
        continuous = exp(-dt)*continuous + share*(2*travel-dt*integral)/.2
        discrete = (.2*discrete + share*2*travel)/(.2+.2*dt)
    return np.array(displacement), np.array(anchors), center_work, rim_work, continuous, discrete


def compare(parts, share=.5):
    model = heated(parts, share)
    out = solve(model)
    steps = out["history"]
    points = np.array([s["support_m"][0][:2] for s in model["steps"]])
    u, anchors, exact, rim, continuous, discrete = reference(points, share)
    center = np.all(np.array(out["sample_m"]) == 0., axis=1)
    actual_u = np.array([s["structure"]["displacement_m"][0][:2] for s in steps])
    actual_a = np.array([np.array(s["anchor_m"])[center, :2] for s in steps])
    dt = np.diff(out["times_s"])
    work = np.array([s["slip_work_J"] for s in steps])
    deposit = sum(s["input_J"] for s in steps)
    external = sum(s["friction_external_W"]*t for s, t in zip(steps, dt))
    rise = steps[-1]["temperature_K"][0]-300.
    return dict(parts_per_edge=parts, share=share, newton_lu=sum(sum(s["iterations"]) for s in steps),
                center_J=float(work[:, center].sum()), exact_center_J=float(exact),
                rim_J=float(work[:, ~center].sum()), exact_rim_J=float(rim),
                max_displacement_error_m=float(np.linalg.norm(actual_u-u, axis=1).max()),
                max_anchor_error_m=float(np.linalg.norm(actual_a-anchors[:, None], axis=2).max()),
                deposited_J=deposit, external_J=float(external), stored_J=sum(s["stored_J"] for s in steps),
                rejected_J=sum(s["rejected_J"] for s in steps),
                worst_imbalance_J=max(abs(s["imbalance_J"]) for s in steps),
                rise_K=rise, reference_rise_K=float(continuous), slip_bias_K=float(rise-discrete),
                time_bias_K=float(discrete-continuous))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=int, help="emit a model with this many subdivisions per edge")
    parser.add_argument("--share", type=float, default=.5)
    parser.add_argument("--pair-limit-m", type=float, help="audit reference motion in emitted model")
    args = parser.parse_args()
    if args.emit is not None:
        case = heated(args.emit, args.share)
        if args.pair_limit_m is not None:
            case["pair_limit_m"] = [args.pair_limit_m]
        print(json.dumps(case))
    elif args.pair_limit_m is not None:
        parser.error("--pair-limit-m requires --emit")
    else:
        for n in (1, 2, 4, 8, 16):
            print(json.dumps(compare(n, args.share)))
