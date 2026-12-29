"""Missing reversible stress heat along the synthetic free-shoe P1 trajectory."""
import json

import numpy as np

from os_physics import solve
from .front_audit import request


def stress_heat(volume, temperature, stress, alpha=2e-5):
    """Heat to supply in J for a straight path with only axial thermal expansion."""
    mid = (temperature[1:]+temperature[:-1])/2
    return alpha*mid*np.diff(stress, axis=0)*volume


def compare(width=2, steps=4, depth=2):
    data = request(width, steps, depth)
    result = solve(data)
    mesh = result["case"]["structure"]
    fields = result["fields"]
    states = [s["structure"] for s in fields["snapshots"]]
    temp = np.asarray(fields["history_K"])[:, mesh["tetrahedra"]].mean(axis=2)
    stress = np.array([s["stress_Pa"] for s in states])[:, :, 0]
    volume = np.array(states[0]["volume_m3"])
    correction = stress_heat(volume, temp, stress)
    heat = sum(r["stop_feedback"]["heat_J"] for r in fields["intervals"])
    return dict(width=width, steps=steps, depth=depth, bath_J=heat,
                missing_input_J=float(correction.sum()),
                absolute_cell_sum_J=float(abs(correction).sum()),
                interval_J=correction.sum(axis=1).tolist())


if __name__ == "__main__":
    for args in [(1, 4), (2, 4), (2, 8), (4, 4)]:
        print(json.dumps(compare(*args)))
