"""First warm iterate. Solve full contact directly on the stored binary bulk."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from .shoe_first_update import trace
from .shoe_rational import eliminate
from os_physics.project import loads


def audit(record):
    model = record["case"]
    mesh = model["structure"]
    stop, = mesh["stops"]
    ids = sorted(set(sum(stop["faces"], [])))
    x = [[F(v) for v in row] for row in mesh["nodes_m"]]
    free = record["free"]
    if (stop["normal"] != [1, 0, 0] or len({x[i][0] for i in ids}) != 1
            or len(free) != 12 or not stop["clip_P1"]):
        raise ValueError("expected planar x stop on the warm coupon")
    gap, k = F(stop["gap_m"]), F(stop["stiffness_N_m3"])
    seed = F(model["stop_feedback"]["initial_Pa"])
    a = [[F(record["bulk"][i][j]) for j in free] for i in free]
    b = [F(record["load"][i]) for i in free]
    for face in stop["faces"]:
        (_, y, z), (_, u, v), (_, w, t) = [x[i] for i in face]
        area = abs((u-y)*(t-z)-(w-y)*(v-z))/2
        for i in face:
            row = free.index(3*i)
            b[row] += k*gap*area/3
            for j in face:
                a[row][free.index(3*j)] += k*area*(1+(i == j))/12
    exact = eliminate(a, b)
    if any(sum(v*u for v, u in zip(r, exact)) != f for r, f in zip(a, b)):
        raise ArithmeticError("nonzero equilibrium residual")
    positions = [free.index(3*i) for i in ids]
    u = [exact[i] for i in positions]
    if min(u) <= gap:
        raise ValueError("full contact unverified")
    first, second = record["solves"]
    steps = [F(first["step"][i])+F(second["step"][i]) for i in positions]
    def native(values):
        return [float(k)*(float(t)-float(gap)) for t in values]

    if native(steps) != record["pressures_Pa"]:
        raise ValueError("full increments do not reproduce pressures")
    results = {}
    for key, values in (("equilibrium", u), ("increment_sum", steps)):
        physical = [k*(t-gap) for t in values]
        rounded = [k*(F(float(t))-gap) for t in values]
        for phase, pressure in (("exact", physical), ("rounded_u", rounded),
                                ("native", list(map(F, native(values))))):
            error = max(abs(p-seed) for p in pressure)
            results[key+"_"+phase] = dict(mismatch_Pa=float(error), accepts=error <= F(3e-8),
                                           signed_Pa=[float(p-seed) for p in pressure])
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bulk", type=Path)
    args = parser.parse_args()
    data = trace(loads(args.bulk.read_text()), swap_bulk=True) if args.bulk else trace()
    print(json.dumps(audit(data), allow_nan=False))
