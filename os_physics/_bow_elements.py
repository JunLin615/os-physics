"""Regular tensor displacement and temperature elements with independent cell boundaries."""
from functools import reduce
from math import lcm

import numpy as np
from numpy.polynomial.legendre import legder, leggauss, legvander
from scipy.linalg import block_diag

from ._bow_patch_rows import top_xyz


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


def mechanics(case, thermal_degree, lateral_degree, *, cells, orders=(2, 2, 2), density=2700., after=None):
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
    shear = case["tangent_N_m3"]
    return mass, stiffness(shear), stiffness(shear[::-1] if after is None else after), B, sensor


def basis(cells, order, length, x):
    """Nodal values and physical slopes, x in (0,1) away from cell ends."""
    i = (x*cells).astype(int)
    nodes = np.linspace(-1, 1, order+1)
    c = np.linalg.inv(legvander(nodes, order))
    t = 2*(x*cells-i)-1
    u = np.zeros((len(x), cells*order+1))
    d = np.zeros_like(u)
    indices = (np.arange(len(x))[:, None], order*i[:, None]+np.arange(order+1))
    u[indices] = legvander(t, order) @ c
    d[indices] = legvander(t, order-1) @ legder(c)*(2*cells/length)
    return u, d


def overlap(n, p, m, q, length, vertical):
    # Every mechanical and thermal break occurs on this uniform refinement.
    k = lcm(n, m)
    t, w = leggauss(max(p, q)+1)
    x = (np.arange(k)[:, None]+(1+t)/2).ravel()/k
    w = np.tile(w*length/(2*k), k)
    u, d = basis(n, p, length, x)
    f, g = basis(m, q, length, x)
    if vertical:
        # The first two coordinates prescribe bottom and top means.
        z = np.linspace(0, 1, m*q+1)
        transform = np.column_stack((1-z, z, np.eye(len(z))[:, 1:-1]))
    else:
        def parity(count, sign):
            eye = np.eye(count)
            out = (eye+sign*eye[::-1])[:, :count//2]
            if sign == 1 and count % 2:
                out = np.column_stack((out, eye[:, count//2]))
            return out

        u = u @ parity(u.shape[1], 1)
        d = d @ parity(d.shape[1], -1)
        # Replace the innermost pair (or center) by unity. Remove
        # the mean from every other mode to preserve face readings.
        modes = parity(f.shape[1], 1)[:, :-1]
        transform = np.column_stack((np.ones(f.shape[1]), modes-w @ f @ modes/length))
    f, g = f @ transform, g @ transform
    weighted = w[:, None]*f
    return f.T @ weighted, g.T @ (w[:, None]*g), u.T @ weighted, d.T @ weighted


def triple(value, *, order=False):
    values = tuple(value) if isinstance(value, (tuple, list)) else (value,)*3
    if len(values) != 3 or any(type(i) is not int or i < 1 or (order and i > 4) for i in values):
        raise ValueError("positive integer counts and orders 1 through 4 required, scalar or xyz")
    return values


def thermal(case, n, p, m, q, *, heat_capacity=2.4e6, conductivity=150., film=1e4):
    n, m = triple(n), triple(m)
    p, q = triple(p, order=True), triple(q, order=True)
    L, H = case["width_m"], case["thickness_m"]
    axes = [overlap(n[i], p[i], m[i], q[i], length, i == 2)
            for i, length in enumerate((L, L, H))]

    def product(i, start):
        return reduce(np.kron, (axis[start+int(i == j)] for j, axis in enumerate(axes)))

    capacity = heat_capacity*product(None, 0)
    conductance = conductivity*sum(product(i, 0) for i in range(3))
    faces = np.eye(m[2]*q[2]+1)[:2]
    conductance += film*reduce(np.kron, (axes[0][0], axes[1][0], faces.T @ faces))
    scale = case["E_Pa"]*case["alpha_per_K"]/(1-2*case["nu"])
    coupling = scale*np.vstack([product(i, 2) for i in range(3)])
    return coupling, capacity, conductance


def matrices(case, grid, after, spec):
    """Independent nodal heat and displacement on one supported square."""
    if not isinstance(grid, dict) or set(grid) != {"cells", "order", "heat_cells", "heat_order"}:
        raise ValueError("grid requires cells, order, heat_cells and heat_order")
    n, m = triple(grid["cells"]), triple(grid["heat_cells"])
    p, q = triple(grid["order"], order=True), triple(grid["heat_order"], order=True)
    mass, old, new, _, row = mechanics(case, 1, 0, cells=n, orders=p,
                                     density=spec["density_kg_m3"], after=after)
    if case["patches_m"] is not None:
        weights = top_xyz(n, p, case["width_m"], case["patches_m"])
        row[:] = 0.
        row[-len(weights):] = weights
    heat = thermal(case, n, p, m, q, heat_capacity=spec["capacity_J_m3_K"],
                   conductivity=spec["conductivity_W_m_K"], film=spec["film_W_m2_K"])
    return mass, old, new, *heat, row
