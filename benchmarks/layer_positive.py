"""Positive quadratic trace averages with an explicit out-of-footprint ledger."""
import json
import numpy as np

from os_physics import mesh, solve
from .layer_taper import model
from .layer_taper_work import trace_system


def bernstein(b):
    return np.column_stack((b*b, 2*b*np.roll(b, -1, axis=1)))


def positive(vertices, triangles, edges, dy, dz):
    mass, load, support = trace_system(vertices, triangles, edges, dy, dz, bernstein)
    # Continuous quadratic Bernstein to Lagrange nodal values. A midpoint
    # sees a quarter of each endpoint coefficient and half the edge one.
    keep = vertices[:, 0] == 0
    index = np.cumsum(keep)-1
    pairs = np.asarray(edges)
    face = pairs[keep[pairs].all(axis=1)]
    weights = mass.sum(axis=0)
    if min(weights) <= 0:
        raise ArithmeticError("unresolved trace weights")
    coefficients = load/weights
    if min(coefficients) < 0 or max(coefficients) > 1:
        raise ArithmeticError("invalid Bernstein average")
    values = coefficients.copy()
    n = int(keep.sum())
    values[n:] = coefficients[n:]/2+coefficients[index[face]].sum(axis=1)/4
    area = dy*dz/9
    ratio = coefficients @ weights/area
    if abs(ratio-1) > 1e-12:
        raise ArithmeticError("unresolved effective area")
    return values, dict(area_ratio=float(ratio),
                        outside_fraction=float(coefficients @ (weights-support)/area),
                        relative_squared_error=float(1+coefficients @ (mass @ coefficients-2*load)/(dy*dz/25)))


def study(a, t, hot=True):
    data = model(a, t, hot)
    grid = mesh.solve(**data["target"])
    solid = solve(data)["mechanics"]
    vertices = np.array(grid["nodes_m"])
    edges = solid["mid_edges"]
    nodes = np.vstack((vertices, vertices[edges].mean(axis=1)))
    reactions = np.vstack((solid["reaction_N"], solid["mid_reaction_N"]))
    rows = {}
    for name, row in solid["stress_sections"].items():
        _, dy, dz = np.subtract(row["upper_m"], row["lower_m"])
        coords = np.abs(vertices-row["taper_peak_m"])
        values, stats = positive(coords, grid["faces"]["x-"], edges, dy, dz)
        work = -values @ reactions[nodes[:, 0] == 0, 0]
        rows[name] = dict(**stats, weak_Pa=float(work/row["effective_area_m2"]),
                          direct_Pa=row["mean_stress_Pa"][0])
    return rows


if __name__ == "__main__":
    print(json.dumps(study(6, 2), allow_nan=False))
