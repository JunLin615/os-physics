"""Hold a diagonal of the unstrained thermal brick fixed across numerical stacks."""
import json
from pathlib import Path
from os_physics import solve


def sample(case):
    probes = {f"{i}-{j}": dict(cell=i, point_m=[.02*f, .01*f, .01*f])
              for i in range(6) for j, f in enumerate((0., .25, .5, .75, 1.))}
    return solve(dict(case, stress_points=probes))["mechanics"]["stress_points"]


if __name__ == "__main__":
    path = Path(__file__).parents[1]/"examples/thermal_solid.json"
    print(json.dumps(sample(json.loads(path.read_text())), allow_nan=False))
