"""Continuous nodal displacement on a regular box with global thermal modes."""
from functools import partial, reduce
import json
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag

from .bow_plane import reference
from .bow_ramp import ramp


def line(cells, length, degree, order=2):
    """Composite unit-mass quadrature and nodal values and physical gradients."""
    if type(cells) is not int or cells < 1:
        raise ValueError("positive integer cell count required")
    if type(order) is not int or order not in (1, 2, 3, 4):
        raise ValueError("mechanical order must be 1 through 4")
    nodes, weights = np.polynomial.legendre.leggauss(max(3, degree+1, order+1))
    x = ((2*np.arange(cells)[:, None]+nodes+1)/cells-1).ravel()
    w = np.tile(weights/(2*cells), cells)
    points = np.linspace(-1, 1, order+1)
    V = np.polynomial.legendre.legvander
    coeff = np.linalg.inv(V(points, order))
    local = V(nodes, order) @ coeff
    slope = V(nodes, order-1) @ np.polynomial.legendre.legder(coeff)*2*cells/length
    shape = np.zeros((len(x), order*cells+1))
    derivative = np.zeros_like(shape)
    for i in range(cells):
        rows = slice(i*len(nodes), (i+1)*len(nodes))
        shape[rows, order*i:order*(i+1)+1] = local
        derivative[rows, order*i:order*(i+1)+1] = slope
    return x, w, shape, derivative


def matrices(case, thermal_degree, lateral_degree, *, cells, orders=(2, 2, 2), density=2700.):
    """Consistent mechanics with x/y reflection symmetry and tensor thermal coupling."""
    if type(thermal_degree) is not int or thermal_degree < 1:
        raise ValueError("positive thermal degree required")
    if type(lateral_degree) is not int or lateral_degree < 0 or lateral_degree % 2:
        raise ValueError("nonnegative even lateral degree required")
    px, py, pz = orders
    nx, ny, nz = cells
    L, H = case["width_m"], case["thickness_m"]
    E, nu = case["E_Pa"], case["nu"]
    volume = L*L*H
    mu = E/(2*(1+nu))
    lam = E*nu/((1+nu)*(1-2*nu))
    data = [line(nx, L, lateral_degree, px), line(ny, L, lateral_degree, py),
            line(nz, H, thermal_degree, pz)]

    def basis(i, j):
        _, _, v, d = data[j]
        if j < 2:
            # One degree of freedom on each reflected pair. Drop the
            # center node for odd fields and keep it once for even ones.
            count = v.shape[1]
            n = count//2
            fold = np.eye(count)[:, :n]
            fold = fold + (-1 if i == j else 1)*fold[::-1]
            if i != j and count % 2:
                fold = np.column_stack((fold, np.eye(count)[:, n]))
            v, d = v @ fold, d @ fold
        return v, d

    field = [[basis(i, j) for j in range(3)] for i in range(3)]
    V = np.polynomial.legendre.legvander
    heat = [V(x, lateral_degree)[:, ::2] for x, *_ in data[:2]]
    z = data[2][0]
    p = V(z, thermal_degree)
    heat.append(np.column_stack(((1-z)/2, (1+z)/2, p[:, 2:]-p[:, :-2])))

    def gram(i, j, a=None, b=None, face=None):
        factors = []
        for k, (_, w, *_) in enumerate(data):
            u = field[i][k][int(k == a)]
            v = heat[k] if j is None else field[j][k][int(k == b)]
            if face is not None and k == 2:
                endpoint = np.eye(u.shape[1])[face]
                factors.append(np.outer(endpoint, endpoint))
            else:
                factors.append(u.T @ (w[:, None]*v))
        return reduce(np.kron, factors)

    mass = density*volume*block_diag(*(gram(i, i) for i in range(3)))
    B = volume*case["alpha_per_K"]*(3*lam+2*mu)*np.vstack(
        [gram(i, None, i) for i in range(3)])

    def block(i, j):
        value = lam*gram(i, j, i, j)+mu*gram(i, j, j, i)
        if i == j:
            value += mu*sum(gram(i, j, k, k) for k in range(3))
        return value

    K = volume*np.block([[block(i, j) for j in range(3)] for i in range(3)])

    def stiffness(shear):
        return K+L**2*block_diag(*(springs[0]*gram(i, i, face=0)
                                    +springs[1]*gram(i, i, face=-1)
                                    for i, springs in enumerate((shear, shear, case["normal_N_m3"]))))

    x, w = data[0][:2]
    sensor = np.zeros(len(K))
    top = reduce(np.kron, ((w*(3*x*x-1)) @ field[2][0][0],
                           data[1][1] @ field[2][1][0], np.eye(pz*nz+1)[-1]))
    sensor[-len(top):] = -15/L*top
    # Same thermal space, using Legendre orthogonality for its two forms.
    _, C, G = reference(dict(case, degree=1), thermal_degree, lateral_degree)
    shear = case["tangent_N_m3"]
    return mass, stiffness(shear), stiffness(shear[::-1]), B, C, G, sensor


def study(space, duration_us, *, orders=None):
    case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
    settings = dict(thermal_degree=6, lateral_degree=4)
    if isinstance(space, tuple):
        if orders is None:
            orders = (2, 2, 2)
        settings["assembly"] = partial(matrices, cells=space, orders=orders)
    elif orders is not None:
        raise ValueError("orders require a tuple of cell counts")
    else:
        case["degree"] = space
    frozen, coupled = [ramp(case, duration_us, feedback=feedback, **settings)
                       for feedback in (False, True)]
    delta = [b["mean_change_rad"]-a["mean_change_rad"]
             for a, b in zip(frozen, coupled, strict=True)]
    return dict(space=space, orders=orders, duration_us=duration_us, feedback_rad=delta,
                coupled=coupled, frozen=frozen)


if __name__ == "__main__":
    for duration in (0., .5, 2.):
        for space in (2, (1, 1, 1), 4, (2, 2, 2)):
            print(json.dumps(study(space, duration), allow_nan=False), flush=True)
