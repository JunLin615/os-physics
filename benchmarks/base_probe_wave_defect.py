"""Check computed time polynomials against exact rational ideal P1 equations."""
import argparse
from fractions import Fraction as Q
import json
from math import gcd, lcm

import numpy as np
from scipy.sparse import csr_matrix

from os_physics.mesh import solve as mesh
from .base_probe_gap import root_upper, upward
from .base_probe_wave_assembly import ideal, rows
from .base_probe_wave_direct import direct
from .base_probe_wave_drag import ACCEL, DRAG, EDGES, INITIAL, SIZE, TAU, TIMES

SCALE = 2**80


def integers(a):
    return np.frompyfunc(int, 1, 1)(np.rint(np.ldexp(a, 80)))


def multiply(matrix, size):
    """Return a scaled exact sparse product with checked int64 limbs."""
    scale = lcm(*(x.denominator for x in matrix.values()))
    divisor = gcd(*(int(scale*x) for x in matrix.values()))
    unit = Q(divisor, scale)
    i, j = zip(*matrix, strict=True)
    values = [int(x/unit) for x in matrix.values()]
    A = csr_matrix((np.array(values, np.int64), (i, j)), shape=(size, size))
    magnitude = int(max(rows(matrix, size))/unit)
    base = 2**34

    def product(x):
        upper = max(abs(x.ravel()))//base+1
        if magnitude*max(base, upper) >= 2**63:
            raise ArithmeticError("reduce limb width or use a smaller mesh")
        hi = np.asarray(x//base, np.int64)
        lo = np.asarray(x % base, np.int64)
        return (A @ hi).astype(object)*base+(A @ lo).astype(object)

    return unit, product


def drive(t):
    for i, value in enumerate(TIMES[1:]):
        if t <= Q(value):
            fraction = (t-Q(TIMES[i]))/(Q(value)-Q(TIMES[i]))
            return [Q(a[i])+fraction*(Q(a[i+1])-Q(a[i])) for a in ACCEL]
    raise ValueError("outside acceleration domain")


def norm_bound(denom, coefficients):
    """Sum coefficient 2-norms divided by their polynomial degree plus one."""
    return sum(root_upper(sum(x*x for x in row))/(j+1)
               for j, row in enumerate(coefficients.T))/denom


def study(n=26, k=2, mirror="", order=20, step_us=25., edges=EDGES, *, trace=None):
    grid = mesh([n, k, k], list(SIZE), "bench", mirror_axes=mirror)
    K, M, volume = ideal(grid)
    size = len(grid["nodes_m"])*3
    edges = np.asarray(edges, float)
    free = [i for i in range(size) if (i//3) % (n+1)]
    tip = [3*i+j for i in grid["node_sets"]["x+"] for j in range(3)]
    basis = np.tile(np.eye(3, dtype=object), (size//3, 1))
    ks, stiffness = multiply(K, size)
    ms, mass = multiply(M, size)
    load = mass(basis)[free]
    im = root_upper(1/min(M[i, i]/2 for i in free))
    sm = root_upper(max(rows(M, size)))
    sk = root_upper(max(rows(K, size)))
    ax = Q(12, 100)*root_upper(1/(2*768000*n*volume))
    ct = ax*(root_upper(Q(2))+2*Q(12, 100)/Q(18, 100*k))
    tau = [Q(x) for x in TAU]
    previous = np.zeros((2, len(free)), object)
    last_sensor = np.array([Q(x)*SCALE for x in INITIAL]*(len(tip)//3), object)
    error = dict(displacement=Q(), velocity=Q(), mechanical_jumps=Q(), sensor=Q(), sensor_jumps=Q())
    areas = np.zeros((len(edges)-1, len(tip)), object)
    records = []
    powers = np.arange(1, order+2, dtype=object)

    def observe(left, right, count, index, gate, terms):
        nonlocal previous, last_sensor
        h = (Q(right)-Q(left))/count
        start = Q(left)+index*h
        u, v, y = [integers(np.array(a).reshape(len(terms), -1).T)
                   for a in zip(*terms, strict=True)]
        U, V = np.zeros((2, size, len(terms)), object)
        U[free], V[free] = u, v
        ds = u[:, 0]-previous[0]
        dv = v[:, 0]-previous[1]
        error["mechanical_jumps"] += sk*root_upper(ds @ ds)+sm*root_upper(dv @ dv)
        error["sensor_jumps"] += max(abs(y[:, 0]-last_sensor))
        previous = u.sum(1), v.sum(1)
        last_sensor = y.sum(1)
        # Derivatives are with respect to normalized time on [0,1].
        def derivative(a):
            return np.column_stack((a[:, 1:]*powers[:-1], np.zeros(len(a), object)))

        error["displacement"] += norm_bound(
            h.denominator, derivative(u)*h.denominator-v*h.numerator)*sk
        mv, ku = mass(V)[free], stiffness(U)[free]
        a, b = drive(start), drive(start+h)
        factors = [ms, h*ms*Q(DRAG), h*ks]+[h*ms*SCALE*x for x in a+b]
        denom = lcm(*(x.denominator for x in factors))
        m, d, k0, *values = [int(x*denom) for x in factors]
        residual = derivative(mv)*m+mv*d+ku*k0
        first, second = np.array(values, object).reshape(2, 3)
        residual[:, 0] += load @ first
        residual[:, 1] += load @ (second-first)
        error["velocity"] += norm_bound(denom, residual)*im
        lag = Q()
        separation = []
        for axis, time_constant in enumerate(tau):
            factor = h/time_constant
            r = derivative(y[axis::3])*factor.denominator
            difference = U[tip][axis::3]-y[axis::3]
            separation.append(max(abs(difference).sum(1)))
            r -= difference*factor.numerator
            lag = max(lag, sum(Q(max(abs(row)), j+1) for j, row in enumerate(r.T))/factor.denominator)
        if trace is not None:
            records.append((start, start+h, separation))
        error["sensor"] += lag
        if gate >= 0:
            areas[gate] += h*(y @ np.array([Q(1, j) for j in powers], object))

    readings, _, steps = direct(n, k, order, step_us, edges=edges, mirror=mirror, observe=observe)
    energy = (error["displacement"]+error["velocity"]+error["mechanical_jumps"])/SCALE
    component = ct*energy+(error["sensor"]+error["sensor_jumps"])/SCALE
    if trace is not None:
        def speed(separation):
            return root_upper(sum(((Q(x, SCALE)+ct*energy+component)/t)**2
                                  for x, t in zip(separation, tau, strict=True)))

        pieces = [(a, b, speed(row)) for a, b, row in records]
        peak = speed([max(axis) for axis in zip(*(r[-1] for r in records), strict=True)])
        trace.update(areas=areas/SCALE, error_m=root_upper(Q(3))*component, speed_m_s=peak,
                     piece_speeds=pieces)
    area_error = Q()
    for j, area in enumerate(areas):
        width = Q(edges[j+1])-Q(edges[j])
        for x, y in zip(area, readings[:, j].ravel(), strict=True):
            area_error = max(area_error, abs(x/(SCALE*width)-Q(y)))
    return dict(n=n, k=k, mirror=mirror, order=order, steps=steps, energy_sqrt_J=upward(energy),
                area_error_nm=upward(area_error*10**9),
                component_nm=upward((component+area_error)*10**9),
                vector_nm=upward(root_upper(Q(3))*(component+area_error)*10**9),
                defect={key: upward(x/SCALE) for key, x in error.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=26)
    parser.add_argument("--k", type=int, default=2)
    parser.add_argument("--mirror", default="")
    parser.add_argument("--order", type=int, default=20)
    parser.add_argument("--step-us", type=float, default=25.)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
