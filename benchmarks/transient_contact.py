"""One free thermal node with independently calculable contact decay."""
import json
from math import exp
from pathlib import Path
from os_physics import solve


def decay(n):
    data = json.loads((Path(__file__).parents[1]/"examples/surface_contact.json").read_text())
    data["structure"]["fixed"] = list(range(24))
    data["patches"][0].update(preload_Pa=1e5)
    data["thermal"].update(fixed_K={str(i):300 for i in range(8) if i != 1},
                           initial_K=[300,310]+[300]*6, capacity_J_m3K=[12e6],
                           times_s=[10*i/n for i in range(n+1)])
    data.update(steps=[{} for _ in range(n)], relaxation=1.)
    return data


if __name__ == "__main__":
    for n in (4,8,16,32):
        out = solve(decay(n))
        steps = out["history"]
        print(json.dumps(dict(n=n, error_K=steps[-1]["temperature_K"][1] - 300 - 10*exp(-1),
                              rejected_J=sum(s["rejected_J"] for s in steps),
                              worst_J=max(abs(s["imbalance_J"]) for s in steps))))
