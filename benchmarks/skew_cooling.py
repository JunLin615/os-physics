"""Separate time and spatial errors during nonlinear anisotropic cooling."""
import argparse
import json

import numpy as np

from os_physics import solve

if __package__:
    from .skew_conduction import L, model
else:
    from skew_conduction import L, model


CAPACITY = 2e6
DURATION = 12.
AMPLITUDE = 60.


def temperature(potential):
    return 300 + 2*potential/(1+np.sqrt(1+.04*potential))


def cooling(n, steps):
    case = model(n, order=1)
    del case["additional_sources"]
    X, _, Z = (np.array(case["structure"]["nodes_m"])/L).T
    potential = AMPLITUDE*np.sin(np.pi*X/2)*np.sin(np.pi*Z/2)
    case.update(initial_K=temperature(potential).tolist(),
                fixed_K={str(i):300 for i in np.flatnonzero((X==0)|(Z==0))},
                times_s=np.linspace(0,DURATION,steps+1).tolist(),
                capacity_J_m3K=[CAPACITY], flux_jump_count=1,
                capacity_law=dict(reference_K=[300], slope_J_m3K2=[.02*CAPACITY],
                                  range_K=[[290,360]]))
    return case


def compare(n, steps):
    result = solve(cooling(n, steps))
    exponent = (2+4)*(np.pi/(2*L))**2*DURATION/CAPACITY
    continuous = np.exp(-exponent)
    implicit = np.exp(-steps*np.log1p(exponent/steps))
    energy = 4*AMPLITUDE*CAPACITY*L**3/np.pi**2
    exact = temperature(AMPLITUDE*continuous)
    at_step = temperature(AMPLITUDE*implicit)
    reading = result["temperature_K"][-1]
    extracted = sum(row["sink_J"] for row in result["intervals"])
    return dict(n=n, steps=steps, corner_K=reading, exact_K=float(exact),
                time_error_K=float(at_step-exact), space_error_K=float(reading-at_step),
                extracted_J=extracted, exact_J=float(energy*(1-continuous)),
                time_error_J=float(energy*(continuous-implicit)),
                space_error_J=float(extracted-energy*(1-implicit)),
                max_imbalance_J=max(abs(row["imbalance_J"]) for row in result["intervals"]),
                jump_rms_W_m2=result["flux_jumps"]["rms_W_m2"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", nargs=2, type=int, metavar=("N","STEPS"))
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(cooling(*args.emit)))
    else:
        for n,steps in ((2,1),(2,8),(2,32),(4,8),(6,8),(6,32)):
            print(json.dumps(compare(n,steps)))
