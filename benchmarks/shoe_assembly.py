"""Freeze the analytic pressure field and solve with the assembly heat ledger."""
import json

import numpy as np

from .free_shoe import case
from os_physics import solve


def request(layers=4, steps=8):
    data = case(layers, steps)
    del data["thermal"]["stop_feedback"]
    compiled = solve(data)["case"]
    mesh = compiled["structure"]
    y = np.array(mesh["nodes_m"])[:, 1]
    law = dict(signed_Pa=(5e12*(1e-5*y/.01-3.7e-6)).tolist(), slope_W_m2K_Pa=.0004)
    compiled["thermal_baths"] = [dict(faces=mesh["stops"][0]["faces"], h_W_m2K=law, bath_K=300.)]
    return compiled


if __name__ == "__main__":
    print(json.dumps(request()))
