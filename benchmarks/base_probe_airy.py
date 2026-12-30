"""Reduce dynamic residual work with divergence-free polynomial Airy stresses."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import prod


def shifted(key, axis, degree):
    return key[:axis]+(degree,)+key[axis+1:]


def gradient(coefficients, axis):
    for key, value in coefficients.items():
        for degree in range(key[axis]-1, -1, -2):
            yield shifted(key, axis, degree), value*(10 if axis == 0 else 20)*(2*degree+1)


def factor(field, axis, side):
    """Multiply a Legendre series by coordinate minus side."""
    result = defaultdict(int)
    for key, value in field.items():
        n = key[axis]
        result[key] -= side*value
        result[shifted(key, axis, n+1)] += Q(n+1, 2*n+1)*value
        if n:
            result[shifted(key, axis, n-1)] += Q(n, 2*n+1)*value
    return {k: v for k, v in result.items() if v}


def airy(i, j, index):
    phi = {index: Q(1)}
    for axis in (i, j):
        for side in ((1,) if axis == 0 else (-1, 1)):
            phi = factor(factor(phi, axis, side), axis, side)
    field = defaultdict(int)
    for a, b in product((i, j), repeat=2):
        for key, value in gradient(phi, i+j-a):
            for k, v in gradient({key: value}, i+j-b):
                field[a, b, k] += v if a == b else -v
    return {k: v for k, v in field.items() if v}


def dual(field):
    result = defaultdict(int)
    for (i, j, k), value in field.items():
        c = value/prod(2*n+1 for n in k)
        if j == 3:
            # Stored divergence. 5*(2 mu)*beta/(rho*alpha) = 1/50 m².
            result[i, j, k] += c/50
            continue
        result[i, j, k] += 5*c
        if i == j:
            for a in range(3):
                result[a, a, k] -= c
    return {k: v for k, v in result.items() if v}


def mixed(i, j, index):
    """Double curl of an off-diagonal symmetric stress potential."""
    phi = {index: Q(1)}
    for axis in range(3):
        for side in ((1,) if axis == 0 else (-1, 1)):
            phi = factor(phi, axis, side)
            if axis not in (i, j):
                phi = factor(phi, axis, side)
    field = defaultdict(int)
    for a, b in product(range(3), repeat=2):
        if a == i or b == j:
            continue
        sign = (1 if (a-i)%3 == 1 else -1)*(1 if (b-j)%3 == 1 else -1)
        for key, value in gradient(phi, 3-i-a):
            for k, v in gradient({key: value}, 3-j-b):
                field[a, b, k] += sign*v
                field[b, a, k] += sign*v
    return {k: v for k, v in field.items() if v}


def transfer(i, j, index):
    """Symmetric stress free on unclamped faces, paired with its divergence."""
    phi = {index: Q(1)}
    for axis in sorted({i, j}):
        for side in ((1,) if axis == 0 else (-1, 1)):
            phi = factor(phi, axis, side)
    field = defaultdict(int)
    for a, b in {(i, j), (j, i)}:
        for k, v in phi.items():
            field[a, b, k] = v
        for k, v in gradient(phi, b):
            field[a, 3, k] += v
    return {k: v for k, v in field.items() if v}


def reduction(order, time_modes=3, *, coupled=False, mass_order=0):
    if type(order) is not int or order < 1:
        raise ValueError("positive trial order required")
    vectors = [airy(i, j, index) for i, j in ((0, 1), (0, 2), (1, 2))
               for index in product(range(order), repeat=3)]
    if coupled:
        vectors.extend(mixed(i, j, index) for i, j in ((0, 1), (0, 2), (1, 2))
                       for index in product(range(order), repeat=3))
    if type(mass_order) is not int or mass_order < 0:
        raise ValueError("nonnegative mass projection order required")
    vectors.extend(transfer(i, j, index) for i in range(3) for j in range(i, 3)
                   for index in product(range(mass_order), repeat=3))
    groups = defaultdict(list)
    for vector in vectors:
        # Reflection of a tensor also changes the sign of components
        # carrying exactly one index along the reflected axis.
        keys = {tuple((k[d]+(i == d)+(j == d)) % 2 for d in (1, 2))
                for i, j, k in vector}
        if len(keys) != 1:
            raise ArithmeticError("mixed reflection parity in a stress basis vector")
        groups[keys.pop()].append(vector)
    blocks = [_project(group, time_modes, coupled or bool(mass_order)) for group in groups.values()]

    def subtract(stress):
        return sum(block(stress) for block in blocks)
    return subtract


def _project(vectors, time_modes, coupled):
    functionals, independent = [], []
    # Rational LDL^T. Reuse the same spatial factor for each local time mode.
    gram = []
    for vector in vectors:
        form = dual(vector)
        i = len(gram)
        row = []
        for j in range(i+1):
            value = sum((v*(vector if i == j else independent[j]).get(k, 0) for k, v in form.items()), Q(0))
            other = row if i == j else gram[j]
            value -= sum(row[k]*gram[k][k]*other[k] for k in range(j))
            row.append(value if i == j else value/gram[j][j])
        if coupled and row[-1] == 0:
            continue  # Exact zero Schur complement of a redundant stress.
        independent.append(vector)
        functionals.append(form)
        if row[-1] <= 0:
            raise ArithmeticError("dependent Airy stresses")
        gram.append(row)

    columns = defaultdict(list)
    for a, form in enumerate(functionals):
        for k, v in form.items():
            columns[k].append((a, v))

    def subtract(stress):
        loads = [[Q(0)]*len(gram) for _ in range(time_modes)]
        for i, j in product(range(3), repeat=2):
            for k, v in stress[i][j].items():
                if v and k[-1] < time_modes:
                    for a, weight in columns.get((i, j, k[:-1]), ()):
                        loads[k[-1]][a] += weight*v
        energy = Q(0)
        for t in range(time_modes):
            if not any(loads[t]):
                continue
            rhs = []
            for load, row in zip(loads[t], gram, strict=True):
                rhs.append(load-sum(a*b for a, b in zip(row[:-1], rhs, strict=True)))
                energy += rhs[-1]**2/row[-1]/(2*t+1)
        return energy
    return subtract
