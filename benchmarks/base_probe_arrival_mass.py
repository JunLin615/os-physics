"""Hold seventh-pulse stiffness and inertial forcing fixed, change relative mass only."""
import argparse
import json

import numpy as np
from scipy.linalg import eigh, solve

from os_physics.mesh import solve as mesh
from os_physics.project import run
from os_physics.solid_modes import _sparse_system
from os_physics.transfer import _project
from .base_probe_arrival import ACC, EDGES, INITIAL_NM, TAU, TICKS, analytic, request
from .base_probe_wave import Pulse, filtered


def system(n):
    data = request(n)
    grid = mesh([n, 2, 2], [.2, .1, .1], "bench")
    probe = data["relative_probes"]["x"]
    vertices, weights, report = _project([probe["point_m"]], grid["nodes_m"],
                                         grid["faces"]["x+"], probe["tolerance_m"])
    if len(vertices) != 1 or report["multiple_indices"]:
        raise ArithmeticError("need one tip projection")
    free, k, m, mass, _ = _sparse_system(**data["structure"])
    count = len(grid["nodes_m"])
    read = np.zeros((2, 3*count))
    for j in range(2):
        read[j, 3*vertices[0]+j] = weights[0]
    read = read[:, free]
    lift = np.tile(np.eye(3)[:, :2], (count, 1))
    # Include moving root before row sums. M and diag(M 1) then give
    # identical body loads for either rigid translation.
    force = -(mass @ lift)[free]
    diagonal = np.asarray(mass.sum(axis=1)).ravel()[free]
    if not np.allclose(force, -diagonal[:, None]*lift[free], rtol=1e-14, atol=0):
        raise ArithmeticError("base load changed")
    root = lift.copy()
    root[free] = 0
    missing = -(mass @ root)[free]
    return data, k.toarray(), m.toarray(), diagonal, read, force, missing


def study(n=12, check=False):
    data, k, m, diagonal, read, force, missing = system(n)
    pulses = [Pulse(tuple(t/10 for t in TICKS), a, tuple(t/10 for t in EDGES), TAU, 0.)
              for a in ACC]
    reference = np.array([analytic(j) for j in range(2)]).T
    memory = -TAU*np.diff(np.exp(-np.array(EDGES)/10000/TAU))*10000/np.diff(EDGES)
    rows = []
    for blend in (0., .5, 1.):
        matrix = (1-blend)*m+blend*np.diag(diagonal)
        square, modes = eigh(k, matrix)
        local = read @ modes
        participation = modes.T @ force
        values = np.outer(memory, np.array(INITIAL_NM)*1e-9)
        pieces = np.array([[filtered(np.sqrt(square), x*part, pulse)
                            for part, pulse in zip(participation.T, pulses)] for x in local])
        values += pieces.sum(axis=1).T
        # Leading absolute displacement coefficient per unit base jerk,
        # before the sensor. Vanishes for a diagonal mass.
        # Use the root columns directly to avoid cancelling nearly equal
        # rigid and relative terms, especially on the longer grids.
        leading = read @ solve(matrix, (1-blend)*missing, assume_a="pos")/6
        error = values-reference
        row = dict(lumped_fraction=blend, cubic_per_jerk=leading.tolist(),
                   minus_reference_m=error.tolist(), norms_m=np.linalg.norm(error, axis=1).tolist(),
                   x_from_y_m=pieces[0, 1].tolist(), y_from_x_m=pieces[1, 0].tolist())
        if check and not blend:
            result = run(data, "base_history")["relative_probes"]
            baseline = np.array([result[j]["candidates"][0]["predicted_m"] for j in "xy"]).T
            row["series_minus_history_m"] = (values-baseline).tolist()
        rows.append(row)
    return dict(cells=[n, 2, 2], rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--n", type=int, nargs="+", default=[6, 12, 24])
    args = parser.parse_args()
    for size in args.n:
        print(json.dumps(study(size, args.check), allow_nan=False), flush=True)
