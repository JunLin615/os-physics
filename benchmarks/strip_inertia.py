"""Early thermal bending with and without structural inertia."""
import argparse
import json
import numpy as np
from strip_startup import case
from os_physics.exchanger import solve


def transient(steps):
    data = case(1,310)
    data.update(cells=8)
    data["startup"].update(times_s=np.linspace(0,.08,steps+1).tolist(), wall_layers=4,
                            inertia=dict(source="synthetic Rayleigh coefficients",
                                         mass_per_s=2.,stiffness_s=2e-6))
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit",type=int)
    parser.add_argument("--added", type=float, help="uniform transverse added mass, kg/m")
    args = parser.parse_args()
    if args.emit is not None:
        if args.emit <= 0:
            parser.error("positive sample count required")
        data = transient(args.emit)
        data["startup"]["inertia"]["transverse_kg_m"] = args.added
        print(json.dumps(data))
    else:
        for n in (8,16,32,64):
            data = transient(n)
            data["startup"]["inertia"]["transverse_kg_m"] = args.added
            out = solve(**data)["startup"]
            dyn = out["inertia"]
            delta = np.array(dyn["minus_static_m_rad"])[:,2]
            print(n,dyn["frequencies_Hz"][0],out["strip_history"][-1]["tip_m_rad"][2],
                  dyn["tip_m_rad"][-1][2],max(abs(delta)))
