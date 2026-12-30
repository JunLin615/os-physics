"""Compare weak work and direct stress at one smooth footprint."""
import json
import numpy as np

from os_physics import mesh, solve
from .layer_brick import basis, rule, solution
from .layer_taper import model


def taper(y, z, dy, dz):
    return np.maximum(0., 1-y/dy)**2*np.maximum(0., 1-z/dz)**2


def interpolation(vertices, triangles, dy, dz):
    """Integrated P2 test on triangles. The three vertex functions have zero mean."""
    total = 0.
    for ids in triangles:
        face = vertices[ids, 1:]
        area = abs(np.linalg.det(face[1:]-face[0]))/2
        mid = (face+np.roll(face, 1, axis=0))/2
        total += area*taper(*mid.T, dy, dz).mean()
    return total


def quadrature():
    # Duffy transform including the (1-u) Jacobian, exact through degree 8.
    nodes, weights = np.polynomial.legendre.leggauss(5)
    u, v = np.meshgrid((nodes+1)/2, (nodes+1)/2)
    bary = np.stack((u, (1-u)*v, (1-u)*(1-v)), axis=-1)
    return bary.reshape(-1, 3), ((1-u)*np.outer(weights, weights)/4).ravel()


def shape(b):
    return np.column_stack((b*(2*b-1), 4*b*np.roll(b, -1, axis=1)))


def trace_system(vertices, triangles, edges, dy, dz, functions=shape):
    """L2 projection onto the continuous P2 trace using one shared mass matrix."""
    mid = {tuple(sorted(pair)): len(vertices)+i for i, pair in enumerate(edges)}
    nodes = np.vstack((vertices, vertices[edges].mean(axis=1)))
    keep = nodes[:, 0] == 0
    index = np.cumsum(keep)-1
    mass = np.zeros((keep.sum(), keep.sum()))
    load = np.zeros(len(mass))
    support = np.zeros(len(mass))
    points, weights = quadrature()
    basis = functions(points)
    for ids in triangles:
        dofs = index[list(ids)+[mid[tuple(sorted(pair))] for pair in zip(ids, np.roll(ids, -1))]]
        face = vertices[ids, 1:]
        jac = abs(np.linalg.det(face[1:]-face[0]))
        mass[np.ix_(dofs, dofs)] += jac*basis.T @ (weights[:, None]*basis)
        # Retain parent coordinates through the two support cuts.
        poly = list(np.eye(3))
        for axis, end in enumerate((dy, dz)):
            clipped = []
            for a, b in zip(poly[-1:]+poly[:-1], poly):
                x, y = a @ face[:, axis]-end, b @ face[:, axis]-end
                if x*y < 0:
                    clipped.append(a+x/(x-y)*(b-a))
                if y <= 0:
                    clipped.append(b)
            poly = clipped
        for b, c in zip(poly[1:], poly[2:]):
            triangle = np.array([poly[0], b, c])
            local = points @ triangle
            w = taper(*(local @ face).T, dy, dz)
            load[dofs] += jac*abs(np.linalg.det(triangle))*(functions(local).T @ (w*weights))
            support[dofs] += jac*abs(np.linalg.det(triangle))*(functions(local).T @ weights)
    return mass, load, support


def project(vertices, triangles, edges, dy, dz):
    mass, load, _ = trace_system(vertices, triangles, edges, dy, dz)
    values = np.linalg.solve(mass, load)
    if not np.allclose(mass @ values, load, atol=1e-19, rtol=1e-12):
        raise ArithmeticError("unresolved trace projection")
    return values, float((mass @ values).sum()), float(values @ load)


def tetra(a, t, hot):
    data = model(a, t, hot)
    grid = mesh.solve(**data["target"])
    solid = solve(data)["mechanics"]
    vertices = np.array(grid["nodes_m"])
    nodes = np.vstack((vertices, vertices[solid["mid_edges"]].mean(axis=1)))
    reactions = np.vstack((solid["reaction_N"], solid["mid_reaction_N"]))
    keep = nodes[:, 0] == 0
    rows = {}
    for name, row in solid["stress_sections"].items():
        _, y, z = row["taper_peak_m"]
        _, dy, dz = np.subtract(row["upper_m"], row["lower_m"])
        y0, z0 = np.abs(nodes[keep, 1:]-[y, z]).T
        area = row["effective_area_m2"]
        coords = np.abs(vertices-[0, y, z])
        integral = interpolation(coords, grid["faces"]["x-"], dy, dz)
        projected, total, norm = project(coords, grid["faces"]["x-"], solid["mid_edges"], dy, dz)
        rows[name] = dict(projected_Pa=float(-projected @ reactions[keep, 0]/area),
                          projected_area_ratio=total/area,
                          relative_squared_error=float(1-norm/(dy*dz/25)),
                          weak_Pa=float(-taper(y0, z0, dy, dz) @ reactions[keep, 0]/area),
                          direct_Pa=row["mean_stress_Pa"][0], area_ratio=float(integral/area))
    return rows


def brick(a, t, hot):
    return readings(solution(a, t, hot))


def readings(state):
    grids, U, residual, laws, profile, *_ = state
    dx = basis(grids[0], 0, 0.)[1]
    slope = dx @ U[0].reshape(len(dx), -1)
    E, nu, alpha = (laws[0][key] for key in ("E_Pa", "nu", "alpha_per_K"))
    stress = E/(1-2*nu)*((1-nu)/(1+nu)*slope-alpha*profile[0])
    axes = [np.sort(np.r_[g, (g[1:]+g[:-1])/2]) for g in grids[1:]]
    rows = {}
    for n, m in ((1, 1), (1, 2), (2, 2)):
        dy, dz = n/400, m/400
        area = dy*dz/9
        moments = [sum(w*(1-r/d)**2*v[0] for r, w, v in rule(g, 0., d))
                   for g, d in zip(grids[1:], (dy, dz))]
        weights = taper(axes[0][:, None], axes[1], dy, dz).ravel()
        rows[f"d{n}{m}-00"] = dict(weak_Pa=float(-weights @ residual[0, :len(weights)]/area),
                                   direct_Pa=float(np.kron(*moments) @ stress/area),
                                   exact_trace=all(d in g for g, d in zip(grids[1:], (dy, dz))))
    return rows


if __name__ == "__main__":
    for a, t in ((6, 2), (6, 4), (12, 4)):
        result = dict(shape=[a, t, t], brick=brick(a, t, True))
        if t == 2:
            result["tetra"] = tetra(a, t, True)
        print(json.dumps(result, allow_nan=False), flush=True)
