"""Constrain the extruded convection reference to uniform through-depth temperature."""
import argparse
import json
import numpy as np
from os_physics import solve
if __package__:
    from .convection_reference import case, series
else:
    from convection_reference import case, series


def slab(n):
    request = case(n)
    half = len(request["structure"]["nodes_m"])//2
    request["isothermal_groups"] = [[i, i+half] for i in range(half)
                                     if str(i) not in request["fixed_K"]]
    return request


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", type=int)
    arg = parser.parse_args().emit
    if arg is not None:
        print(json.dumps(slab(arg)))
    else:
        for n in (2, 4, 8):
            result = solve(slab(n))
            reading = np.array(result["temperature_K"])[result["metadata"]["probe"]]-273.15
            maximum = max(abs(g["into_group_W"][0]) for g in result["isothermal"])
            print(n, dict(temperature_C=reading.tolist(), error_K=float(reading[0]-series(40)),
                          max_transfer_W=maximum, residual_W=result["residual_W"]))
