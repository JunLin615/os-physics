"""Synthetic hot shoe, independently refining slip steps and rigid-face integration."""
import argparse
import json

import numpy as np

from os_physics import surface_contact
from .shoe_branches import model


def case(divisions=2, level=1, n=2, mu=.2):
    if any(type(k) is not int or k < 1 for k in (divisions, n)):
        raise ValueError("positive subdivisions and steps per stroke required")
    body = model(1, 0., divisions=divisions)["structure"]
    stop, = body.pop("stops")
    body.pop("energy_audit")
    body.pop("prescribed_m")
    xyz = np.array(body["nodes_m"])
    body["fixed"] = [3*i+j for i, x in enumerate(xyz[:, 0]) if x == 0 for j in range(3)]
    patch = dict(faces=stop["faces"], kn_Pa_m=stop["stiffness_N_m3"], gap_m=stop["gap_m"],
                 kt_Pa_m=1e12, mu=mu, interior_level=level, slope_W_KN=.01, bath_K=290.)
    # Separate withdrawal, open translation and re-engagement.
    waypoints = 1e-6*np.array([[0, 0, 0], [0, 1, 0], [1, 1, 0], [1, -1, 0],
                               [0, -1, 0], [0, 0, 0]])
    steps = [dict(support_m=[waypoints[0].tolist()])]
    for a, b in zip(waypoints, waypoints[1:]):
        steps.extend(dict(support_m=[s.tolist()]) for s in np.linspace(a, b, n+1)[1:])
    thermal = dict(initial_K=[306.]*len(xyz), fixed_K={}, reference_K=300.,
                   times_s=np.r_[0., .00125*(1+np.arange(len(steps))/n)].tolist(),
                   conductivity_W_mK=[10.], capacity_J_m3K=[1e6], nodal_power_W=[0.]*len(xyz))
    return dict(structure=body, patches=[patch], steps=steps, thermal=thermal,
                friction_heat_to_faces=[1.], relaxation=1., tolerance_K=1e-10)


def compare(divisions=2, level=1, n=2):
    result = dict(divisions=divisions, level=level, n=n, samples=[])
    try:
        live, control = [surface_contact.solve(**case(divisions, level, n, mu)) for mu in (.2, 0.)]
    except RuntimeError as exc:
        return dict(result, unresolved=str(exc))
    for row, ref in zip(live["history"], control["history"]):
        r, = row["resultants"]
        dp = np.array(row["pressure_Pa"])-ref["pressure_Pa"]
        result["samples"].append(dict(
            time_s=row["time_s"], force_N=r["force_N"], closed_m2=r["closed_m2"],
            delta_pressure_Pa=[float(dp.min()), float(dp.max())],
            delta_out_W=float(sum(row["heat_out_W"])-sum(ref["heat_out_W"])),
            delta_peak_abs_K=float(max(abs(np.array(row["temperature_K"])-ref["temperature_K"]))),
            slip_J=r["slip_work_J"], cumulative_J=r["cumulative_slip_work_J"],
            stored_shear_J=r["shear_elastic_J"], clipping_N=r["normal_error_N"][0],
            imbalance_J=row["imbalance_J"]))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, default=2)
    parser.add_argument("--level", type=int, default=1)
    parser.add_argument("--n", type=int, default=2)
    parser.add_argument("--emit", action="store_true")
    args = vars(parser.parse_args())
    if args.pop("emit"):
        print(json.dumps(dict(kind="surface_contact", **case(**args)), allow_nan=False))
    else:
        print(json.dumps(compare(**args), allow_nan=False))
