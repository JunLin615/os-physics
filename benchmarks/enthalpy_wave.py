"""Exact travelling thermal profile with opposite storage and conductivity slopes."""
import argparse
import json

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from os_physics import solve

if __package__:
    from .skew_conduction import ALPHA, L, model
else:
    from skew_conduction import ALPHA, L, model


C = 2e6
V = 4/(C*L)
END = 10.


def h(u):
    return u-.0025*u*u


def ds(u):
    return (1+.02*u)/(20+h(u))


def rise(s):
    return brentq(lambda u: quad(ds, 0, u)[0]-s, 0, 60)


def reference():
    shift = V*END/L

    def integral(start, f):
        return quad(lambda u: f(u)*ds(u), rise(start), rise(start+1))[0]

    energy = C*L**3*(integral(shift, h)-integral(0, h))
    lift = ALPHA*L*integral(shift, lambda u: u+.01*u*u)
    u = rise(.5+shift)
    return dict(mid_K=300+u, mid_W=-L**2*V*C*(20+h(u)), stored_J=energy, lift_m=lift)


def wave(n, steps):
    case = model(n)
    del case["additional_sources"]
    z = np.asarray(case["structure"]["nodes_m"])[:, 2]
    times = np.linspace(0, END, steps+1)
    levels = {p: 300+rise(p/L) for p in np.unique(z)}
    boundaries = {p: [300+rise((p+V*t)/L) for t in times] for p in (0., L)}
    case.update(initial_K=[levels[p] for p in z], times_s=times.tolist(),
                fixed_K={str(i): boundaries[p] for i, p in enumerate(z) if p in boundaries},
                capacity_J_m3K=[C], capacity_law=dict(reference_K=[300], slope_J_m3K2=[-.005*C],
                                                      range_K=[[290, 360]]),
                heat_sections={side: dict(origin_m=[0, 0, L/2], normal=[0, 0, 1], side=side)
                               for side in ("plus", "minus")})
    return case


def compare(n, steps):
    case = wave(n, steps)
    result = solve(case)
    xyz = np.asarray(case["structure"]["nodes_m"])
    mid = np.linalg.norm(xyz-[L/2, .75*L, L/2], axis=1).argmin()
    if not np.allclose(xyz[mid], [L/2, .75*L, L/2], rtol=0., atol=1e-14):
        raise ValueError("use even n for the central vertex")
    uz = np.asarray(result["structure"]["displacement_m"])[case["observe"], 2]
    exact = reference()
    return dict(n=n, steps=steps, mid_error_K=result["temperature_K"][mid]-exact["mid_K"],
                power_error_W={side: data["net_W"]-exact["mid_W"]
                               for side, data in result["heat_sections"].items()},
                stored_error_J=sum(r["stored_J"] for r in result["intervals"])-exact["stored_J"],
                max_imbalance_J=max(abs(r["imbalance_J"]) for r in result["intervals"]),
                max_lift_error_m=float(max(abs(uz-exact["lift_m"]))))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", nargs=2, type=int, metavar=("N", "STEPS"))
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(wave(*args.emit)))
    else:
        print(json.dumps(reference()))
        for n, steps in ((2, 8), (4, 8), (4, 32), (6, 32)):
            print(json.dumps(compare(n, steps)))
