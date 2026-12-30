"""Exact integrals for binary trial coefficients on the ideal decimal rod."""
import json
from fractions import Fraction as Q
from itertools import product
from math import isqrt, lcm

import numpy as np

from os_physics.monitor_bracket import _round
from .layer_work_bounds import candidate

# Local powers on [0,1], one column per node.
N = np.array([[1, 0, 0], [-3, 4, -1], [2, -4, 2]], dtype=object)
H = [[1, 0, -3, 2], [0, 1, -2, 1], [0, 0, 3, -2], [0, 0, -1, 1]]
SHAPE = (4, 7, 7)


def derivative(a):
    return [i*v for i, v in enumerate(a) if i]


def outer(a, b, c):
    return np.multiply.outer(np.multiply.outer(np.asarray(a, object), b), c)


def bubbles(side):
    # eta = s−1 or s. Use plain integers for polynomial products.
    eta = np.array([side-1, 1], object)
    square = np.convolve(eta, eta)
    b = -square
    b[0] += 1
    base = np.convolve(b, b)
    return [base, np.convolve(base, square)], [[1], square]


def corrections(cell, y, z, coeff):
    out = np.zeros((6, 2, *SHAPE), object)

    def add(index, component, factor, a, b, c):
        block = outer(a, b, c)
        for j in range(2):
            out[component, j, :len(a), :len(b), :len(c)] += (factor*coeff[index, j])*block

    by, sy = bubbles(y)
    bz, sz = bubbles(z)
    # Axial length h=1/300 m. Transverse derivative h*d/dy=(2/3)*d/ds.
    d = Q(2, 3)
    for k, u in enumerate(H):
        node = 2*cell+k
        if node >= 12:
            continue
        v = derivative(u)
        w = derivative(v)
        for m, n in product(range(2), repeat=2):
            index = 8*node+4*m+2*n
            add(index, 0, d*d, u, derivative(derivative(by[m])), sz[n])
            add(index, 1, 1, w, by[m], sz[n])
            add(index, 3, -d, v, derivative(by[m]), sz[n])
            add(index+1, 0, d*d, u, sy[n], derivative(derivative(bz[m])))
            add(index+1, 2, 1, w, sy[n], bz[m])
            add(index+1, 5, -d, v, sy[n], derivative(bz[m]))
    for m, n in product(range(2), repeat=2):
        index = 96+4*cell+2*m+n
        add(index, 1, d*d, [1], by[m], derivative(derivative(bz[n])))
        add(index, 2, d*d, [1], derivative(derivative(by[m])), bz[n])
        add(index, 4, -d*d, [1], derivative(by[m]), derivative(bz[n]))
    return out


def apply(matrix, data, axis):
    return np.moveaxis(np.tensordot(matrix, data, axes=(1, axis)), 0, axis)


def base(cell, y, z, fields, hot, E, nu):
    values = fields[:, 2*cell:2*cell+3, 2*y:2*y+3, 2*z:2*z+3, :]
    for axis in (1, 2, 3):
        values = apply(N, values, axis)
    grad = []
    for i, scale in enumerate((300, 200, 200)):
        matrix = np.array([[0, scale, 0], [0, 0, 2*scale], [0, 0, 0]], object)
        grad.append(apply(matrix, values, i+1))
    stress = np.zeros((6, 2, *SHAPE), object)
    strain = stress[:, :, :3, :3, :3]
    for j, (a, b) in enumerate(((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (2, 0))):
        strain[j] = Q(1, 2)*(grad[a][b]+grad[b][a]).transpose(3, 0, 1, 2)
    if hot:
        profile = [10, 12, 14, 11, 8, 10, 12]
        alpha = Q(1+cell//3, 100000)
        strain[:3, 0, 0, 0, 0] -= alpha*profile[cell]
        strain[:3, 0, 1, 0, 0] -= alpha*(profile[cell+1]-profile[cell])
    strain[:3] += nu/(1-2*nu)*strain[:3].sum(axis=0)
    strain *= E/(1+nu)
    strain[0, 0, 0, 0, 0] -= Q(350000000*cell, 300)
    strain[0, 0, 1, 0, 0] -= Q(350000000, 300)
    return stress


def integrated(stress, E, nu):
    """Integer Hilbert matrices integrate each monomial pair exactly."""
    scale = lcm(*(v.denominator for v in stress.flat))
    values = np.array([int(v*scale) for v in stress.flat], object).reshape(stress.shape)
    dual = values
    divisor = scale**2*300*200**2*E
    for axis, size in enumerate(SHAPE, 2):
        den = lcm(*range(1, 2*size))
        matrix = np.array([[den//(i+j+1) for i in range(size)] for j in range(size)], object)
        dual = apply(matrix, dual, axis)
        divisor *= den
    trace = values[:3].sum(axis=0).reshape(2, -1)
    weighted = dual[:3].sum(axis=0).reshape(2, -1)
    dual[3:] *= 2
    a = values.transpose(1, 0, 2, 3, 4).reshape(2, -1)
    b = dual.transpose(1, 0, 2, 3, 4).reshape(2, -1)
    return ((1+nu)*(a @ b.T)-nu*(trace @ weighted.T))/divisor


def study(hot):
    gram, _, fields = candidate(6, 2, hot)
    floating = np.linalg.solve(gram[:120, :120], gram[:120, 120:])
    coeff = np.vectorize(Q, otypes=[object])(floating)
    fields = np.vectorize(Q, otypes=[object])(fields)
    if np.any(fields[:, 0, :, :, 0]) or np.any(fields[1:, 0, :, :, 1]):
        raise ArithmeticError("nonzero clamp data")
    for y, z in product(range(5), repeat=2):
        if fields[0, 0, y, z, 1] != Q((y-2)**2+(z-2)**2, 8):
            raise ArithmeticError("incorrect lift")
    J = Q()
    terms = np.zeros((2, 2), object)
    for cell, y, z in product(range(6), range(2), range(2)):
        E, nu = (70000000000, Q(23, 100)) if cell < 3 else (35000000000, Q(31, 100))
        if not hot:
            nu = Q()  # The analytic cold control sets both Poisson ratios to zero.
        raw = base(cell, y, z, fields, hot, E, nu)
        J -= integrated(raw, E, nu)[0, 1]
        terms += integrated(raw-corrections(cell, y, z, coeff), E, nu)
    if terms[0, 1] != terms[1, 0] or min(terms.diagonal()) < 0:
        raise ArithmeticError("invalid complementary energies")
    center = J+terms[0, 1]/2
    square = terms[0, 0]*terms[1, 1]/4
    den = 1 << 100
    root = isqrt(int(square*den**2))
    radius = Q(root+(root**2 < square*den**2), den)
    return dict(heated=hot, direct_N=str(J), center_N=str(center), radius_squared_N2=str(square),
                limits_N=[_round(center-radius, -1), _round(center+radius)])


if __name__ == "__main__":
    for hot in (False, True):
        print(json.dumps(study(hot), allow_nan=False), flush=True)
