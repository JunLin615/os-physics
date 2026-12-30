"""Independent Cartesian polynomial assembly for the synthetic two-layer rod."""
from itertools import combinations, combinations_with_replacement
import json
from math import factorial

import numpy as np

from os_physics import mesh, solve
from .layer_crossing import crossing_case

PAIRS = list(combinations_with_replacement(range(3), 2))


def monomial(x):
    return [1., *x, *(x[i]*x[j] for i, j in PAIRS)]


def strains(vertices, nodes):
    # Work in centimetres to condition the polynomial fit. Each column
    # of the inverse interpolates one of the ten nodal basis functions.
    coeff = np.linalg.inv([monomial(x*100) for x in nodes])
    unit = np.eye(3)
    for x in vertices*100:
        derivative = np.vstack((np.zeros(3), unit,
                                [x[i]*unit[j]+x[j]*unit[i] for i, j in PAIRS]))
        grad = coeff.T @ derivative*100
        tensor = np.einsum("ni,kj->nkij", grad, unit).reshape(30, 3, 3)
        yield .5*(tensor+tensor.swapaxes(1, 2))


def thermal_weights(x, profile):
    """Volume averages of temperature times each linear barycentric weight."""
    lo, hi = min(x), max(x)
    right = x == hi
    r = int(sum(right))
    l = 4-r
    axis = np.linspace(0., .02, len(profile))
    cuts = [lo, *axis[(lo < axis) & (axis < hi)], hi]
    points, weights = np.polynomial.legendre.leggauss(3)
    answer = np.zeros(4)
    for a, b in zip(cuts, cuts[1:]):
        # u = sum of the r right-end barycentric weights is Beta(r,l).
        # At fixed u the conditional mean splits equally on each side.
        for t, w in zip(points, weights):
            position = (a+b+(b-a)*t)/2
            u = (position-lo)/(hi-lo)
            pdf = 6*u**(r-1)*(1-u)**(l-1)/(factorial(r-1)*factorial(l-1))
            rise = np.interp(position, axis, profile)
            answer += w*(b-a)/(2*(hi-lo))*pdf*rise*np.where(right, u/r, (1-u)/l)
    return answer


def assemble(grid, options, profile, *, nodal=False):
    if nodal and np.shape(profile) != (len(grid["nodes_m"]),):
        raise ValueError("expected one temperature per target vertex")
    xyz = np.array(grid["nodes_m"])
    edges = sorted({tuple(sorted(p)) for cell in grid["tetrahedra"]
                    for p in combinations(cell, 2)})
    index = {edge: len(xyz)+i for i, edge in enumerate(edges)}
    nodes = np.vstack((xyz, [xyz[list(e)].mean(axis=0) for e in edges]))
    size = nodes.size
    stiffness = np.zeros((2, size, size))
    loads = np.zeros((2, size))
    records = []
    # Exact second moments, E[lambda_i lambda_j]=(1+delta_ij)/20.
    moments = (np.eye(4)+1)/20
    for cell in grid["tetrahedra"]:
        corners = xyz[cell]
        side = int(corners[:, 0].mean() > .01)
        law = options["materials"][side]
        nu = law["nu"]
        twice_mu = law["E_Pa"]/(1+nu)
        lam = twice_mu*nu/(1-2*nu)
        volume = abs(np.linalg.det(corners[1:]-corners[0]))/6
        ids = cell+[index[tuple(sorted(p))] for p in combinations(cell, 2)]
        dofs = (np.array(ids)[:, None]*3+np.arange(3)).ravel()
        eps = np.array(list(strains(corners, nodes[ids])))
        trace = np.trace(eps, axis1=2, axis2=3)
        sigma = twice_mu*eps+lam*trace[..., None, None]*np.eye(3)
        stiffness[side][np.ix_(dofs, dofs)] += volume*np.einsum(
            "ab,aijk,bljk->il", moments, eps, sigma, optimize=True)
        # P2 basis integrals are -1/20 at corners, 1/5 at edge nodes.
        body = law["rho_kg_m3"]*np.asarray(options["gravity_m_s2"])
        force = np.kron([-.05]*4+[.2]*6, body)
        beta = (twice_mu+3*lam)*law["alpha_per_K"]
        weights = (moments @ np.asarray(profile)[cell] if nodal
                   else thermal_weights(corners[:, 0], profile))
        force += beta*(weights @ trace)
        loads[side, dofs] += volume*force
        records.append((dofs, sigma, beta, corners))
    for face, pressure in options["tractions"]:
        a, b, c = xyz[face]
        area = np.linalg.norm(np.cross(b-a, c-a))/2
        for pair in combinations(face, 2):
            k = index[tuple(sorted(pair))]
            loads[1, 3*k:3*k+3] += area*np.array(pressure)/3
    free = np.repeat(nodes[:, 0] > 0, 3)
    u = np.zeros(size)
    u[free] = np.linalg.solve(stiffness.sum(axis=0)[np.ix_(free, free)], loads.sum(axis=0)[free])
    stresses = {}
    for i, (dofs, sigma, beta, corners) in enumerate(records):
        for j, point in enumerate(corners):
            rise = (profile[grid["tetrahedra"][i][j]] if nodal else
                    np.interp(point[0], np.linspace(0., .02, len(profile)), profile))
            s = np.einsum("a,aij->ij", u[dofs], sigma[j])-beta*rise*np.eye(3)
            stresses[f"{i}-{j}"] = s[[0, 1, 2, 0, 1, 2], [0, 1, 2, 1, 2, 0]]
    return nodes, edges, stiffness, loads, u, stresses


def jumps(grid, stress):
    """Interface traction jumps at triangle corners, always using +x."""
    x = np.array(grid["nodes_m"])
    traces = {}
    for i, cell in enumerate(grid["tetrahedra"]):
        face = tuple(sorted(k for k in cell if x[k, 0] == .01))
        if len(face) == 3:
            sign = 1 if x[cell, 0].mean() < .01 else -1
            values = np.array([stress[f"{i}-{cell.index(k)}"][[0, 3, 5]] for k in face])
            traces.setdefault(face, {})[sign] = values
    return [dict(face=list(face), left_minus_right_Pa=(pair[1]-pair[-1]).tolist())
            for face, pair in traces.items()]


def study(n, heated):
    model, _ = crossing_case(n, heated)
    grid = mesh.solve(**model["target"])
    nodes, edges, K, f, u, stress = assemble(grid, model["mechanics"], model["rise_K"][:n+1])
    result = solve(model)["mechanics"]
    mids = {tuple(edge): v for edge, v in zip(result["mid_edges"], result["mid_displacement_m"],
                                                strict=True)}
    other = np.vstack((result["displacement_m"], [mids[e] for e in edges])).ravel()
    interface = nodes[:, 0] == .01

    def equilibrium(v):
        residual = (K @ v-f).reshape(2, -1, 3)
        joint = residual[:, interface]
        return dict(side_N=joint.sum(axis=1).tolist(),
                    imbalance_N=float(abs(joint.sum(axis=0)).max()),
                    free_N=float(abs(residual.sum(axis=0)[nodes[:, 0] > 0]).max()))

    delta = [stress[k]-row["stress_Pa"] for k, row in result["stress_points"].items()]
    return dict(independent=equilibrium(u), replay=equilibrium(other),
                displacement_error_m=float(abs(u-other).max()),
                stress_error_Pa=np.max(np.abs(delta), axis=0).tolist(),
                jumps=jumps(grid, stress),
                stress_Pa={k: v.tolist() for k, v in stress.items()})


if __name__ == "__main__":
    print(json.dumps({f"{n}-{state}": study(n, state == "hot")
                      for n in (3, 6) for state in ("cold", "hot")}, allow_nan=False))
