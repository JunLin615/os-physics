"""Antisymmetric thermal decay of a continuous slab between two mixed volumes."""
import argparse
import json
from math import cos, exp, pi, sin
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from os_physics.exchanger import solve


def study(layers):
    case = json.loads((Path(__file__).parents[1]/"studies/wall_strip.json").read_text())
    case.update(cells=1, cold_capacity_W_K=1, axial_conduction=False, axial_reference_tolerance=None)
    del case["wall_strip"]["anchors"]["end"]
    length, width, depth = case["length_m"], case["width_m"], case["thickness_m"]
    g = 2*case["wall_k_W_mK"]*length*width/depth
    film = length*width*case["hot_h_W_m2K"]
    wall, fluid, rate = 42., 1., 1.
    tau = wall/(2*g)
    # x=2y/depth. The wall perturbation is sin(lambda*x) exp(-lambda^2 t/tau).
    def amplitude(z):
        return sin(z)+g/film*z*cos(z)

    def balance(z):
        return (rate-fluid*z*z/tau)*amplitude(z)+g*z*cos(z)

    z = brentq(balance,pi/2,pi,xtol=1e-14)
    # Exact steady thermal circuit with two flow, film and half-wall resistances.
    mid = (case["hot_inlet_K"]+case["cold_inlet_K"])/2
    power = (case["hot_inlet_K"]-mid)/(1/rate+1/film+1/g)
    hot = case["hot_inlet_K"]-power/rate
    x = (2*np.arange(layers)+1)/layers-1
    times = [0., .02, .1, .5]
    exact = []
    for t in times:
        decay = exp(-z*z*t/tau)
        temp = hot+amplitude(z)*decay
        centers = mid+power/g*x+np.sin(z*x)*decay
        gradient = (2*power/g+6*decay*(sin(z)/z**2-cos(z)/z))/depth
        exact.append((np.r_[temp,2*mid-temp,centers],-case["wall_strip"]["alpha_per_K"]*length*gradient))
    case["startup"] = dict(source="synthetic antisymmetric slab mode, 1 K sine amplitude",
                           initial_K=exact[0][0].tolist(), times_s=times, wall_layers=layers,
                           hot_J_K=fluid, cold_J_K=fluid, wall_J_K=wall)
    return case, exact, z, tau/z**2


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit",type=int)
    args = parser.parse_args()
    if args.emit is not None:
        if args.emit < 1:
            parser.error("positive layer count required")
        print(json.dumps(study(args.emit)[0]))
    else:
        print("layers max_error_K angle_error_0_20_100_500ms_urad")
        errors = []
        for n in (2,4,8,16,32):
            data, exact, z, decay = study(n)
            result = solve(**data)["startup"]
            values = result["thermal"]["history_K"]
            angles = [row["tip_m_rad"][2] for row in result["strip_history"]]
            dt = np.asarray(values)-np.array([x[0] for x in exact])
            da = np.asarray(angles)-np.array([x[1] for x in exact])
            print(n,np.max(abs(dt)),*(da*1e6))
            errors.append(np.max(abs(da)))
        print("lambda",z,"decay_time_s",decay,"exact_angles_rad",*[x[1] for x in exact])
        if errors[-1] >= errors[-2]/3 or np.max(abs(dt)) >= .01:
            raise ArithmeticError("check thermal mode convergence")
