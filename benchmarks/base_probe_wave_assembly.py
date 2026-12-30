"""Assembly perturbations for the eighth synthetic P1 cantilever."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
import json

from os_physics.mesh import solve as mesh
from os_physics.solid_modes import _sparse_system
from .base_probe_gap import root_upper, upward
from .base_probe_wave_drag import ACCEL, DRAG, SIZE, TIMES, request


def cross(a, b):
    return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def ideal(grid):
    """Uniform decimal geometry. Compute rational Lamé bilinear forms."""
    n, k, _ = grid["shape"]
    hx, hy, hz = Q(12, 100*n), Q(24, 100*k), Q(18, 100*k)
    volume = hx*hy*hz/6
    lengths = (hx, hy, hz)

    def node(i):
        return i % (n+1), i//(n+1) % (k+1), i//((n+1)*(k+1))

    @cache
    def element(edges):
        vertices = [(0, 0, 0), *edges]
        for axis in range(3):
            if not any(all(abs(x-y) == (i == axis) for i, (x, y) in enumerate(zip(u, v, strict=True)))
                       for u in vertices for v in vertices):
                raise ArithmeticError("missing Cartesian edge")
        a, b, c = [tuple(h*i for h, i in zip(lengths, row, strict=True)) for row in edges]
        determinant = dot(a, cross(b, c))
        if determinant != 6*volume:
            raise ArithmeticError("expected positive uniform tetrahedra")
        gradients = [tuple(x/determinant for x in row)
                     for row in (cross(b, c), cross(c, a), cross(a, b))]
        gradients.insert(0, tuple(-sum(column) for column in zip(*gradients, strict=True)))
        # At nu=1/4 lambda=mu=768000 Pa.
        entries = []
        for i, g in enumerate(gradients):
            for j, h in enumerate(gradients):
                for d in range(3):
                    for e in range(3):
                        value = 768000*volume*((d == e)*dot(g, h)+g[d]*h[e]+g[e]*h[d])
                        inertia = 60*volume*(1+(i == j))*(d == e)
                        if value or inertia:
                            entries.append((i, d, j, e, value, inertia))
        return entries

    K, M = defaultdict(Q), defaultdict(Q)
    for ids in grid["tetrahedra"]:
        origin = node(ids[0])
        edges = tuple(tuple(x-y for x, y in zip(node(j), origin, strict=True)) for j in ids[1:])
        for i, d, j, e, value, inertia in element(edges):
            pair = 3*ids[i]+d, 3*ids[j]+e
            if value:
                K[pair] += value
            if inertia:
                M[pair] += inertia
    return K, M, volume


def rows(A, size):
    result = [Q(0)]*size
    for (i, _), x in A.items():
        result[i] += abs(x)
    return result


def difference(array, ideal, row, col):
    delta = defaultdict(Q, ideal)
    for (i, j), value in array.todok().items():
        delta[row[i], col[j]] -= Q(float(value))
    return delta


def study(n=26, k=2, mirror=""):
    grid = mesh([n, k, k], list(SIZE), "bench", mirror_axes=mirror)
    structure = request(n, k)["structure"]
    structure["tetrahedra"] = grid["tetrahedra"]
    free, stiffness, _, mass, _ = _sparse_system(**structure)
    K, M, volume = ideal(grid)
    free = free.tolist()
    size = mass.shape[0]
    active = set(free)
    K = {ij: x for ij, x in K.items() if set(ij) <= active}
    dK = difference(stiffness, K, free, free)
    dM = difference(mass, M, range(size), range(size))
    skew = max(abs(dM.get((j, i), 0)-x) for (i, j), x in dM.items())
    column = rows({(j, i): x for (i, j), x in dM.items()}, size)
    kr, mr = rows(dK, size), rows(dM, size)
    # Each tetrahedron contributes rho V/20 times (I + 11^T).
    diagonal = [M[i, i]/2 for i in range(size)]
    inv = root_upper(1/min(diagonal))
    delta = root_upper(max(mr)*max(column))*inv**2
    omega = root_upper(max(rows(K, size)))*inv
    # Axial paths have one x edge in each successive brick.
    ax = Q(12, 100)*root_upper(1/(2*768000*n*volume))
    transverse = ax*(root_upper(Q(2))+2*Q(12, 100)/Q(18, 100*k))
    compliance = root_upper(ax**2+2*transverse**2)
    kappa = transverse*root_upper(sum(kr[i]**2/diagonal[i] for i in free))
    force = root_upper(sum(mr[i]**2/diagonal[i] for i in free))
    peak = max(root_upper(sum(Q(x)**2 for x in a)) for a in ACCEL.T)
    tv = sum(root_upper(sum((Q(x)-Q(y))**2 for x, y in zip(a, b, strict=True)))
             for a, b in zip(ACCEL.T[:-1], ACCEL.T[1:], strict=True))
    time = Q(TIMES[-1])
    total = root_upper(1200*6*n*k*k*volume)
    energy = total*time*peak
    beta = force*peak+delta*(total*tv+Q(DRAG)*energy)+kappa*energy
    loss = delta+time*(kappa+delta*omega)
    if loss >= 1:
        raise ArithmeticError("perturbation unresolved")
    bound = time*beta/(1-loss)
    # Match the same physical yz location on the ideal end plane.
    # Each tangential derivative along a face edge is bounded by
    # twice the component bound divided by that edge length.
    drift = Q(0)
    for i in grid["node_sets"]["x+"]:
        _, y, z = grid["nodes_m"][i]
        j = i//(n+1)
        drift = max(drift, abs(Q(y)*100*k/24-j % (k+1))+abs(Q(z)*100*k/18-j//(k+1)))
    geometry = 2*compliance*energy*drift
    return dict(n=n, k=k, mirror=mirror, stiffness_error_N_m=upward(max(kr)),
                mass_error_kg=upward(max(mr)), registration_nm=upward(geometry*10**9),
                mass_skew_kg=upward(skew), relative_mass=upward(delta), stiffness_per_s=upward(kappa),
                energy_error_sqrt_J=upward(bound), compliance_m_sqrt_J=upward(compliance),
                reading_nm=upward((compliance*bound+geometry)*10**9))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=26)
    parser.add_argument("--k", type=int, default=2)
    parser.add_argument("--mirror", default="")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
