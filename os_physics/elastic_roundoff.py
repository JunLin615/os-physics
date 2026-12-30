"""Exact displacement error attribution for small linear elastic systems."""
from fractions import Fraction
from numbers import Integral


def _number(value):
    if isinstance(value, bool):
        raise ValueError("expected a real stiffness, load or displacement")
    if isinstance(value, Integral):
        return Fraction(int(value))
    if isinstance(value, Fraction):
        return value
    try:
        p, q = value.as_integer_ratio()
    except (AttributeError, OverflowError, ValueError) as exc:
        raise ValueError("expected finite numeric entries") from exc
    return Fraction(int(p), int(q))


def _dot(a, b):
    return sum(x*y for x, y in zip(a,b,strict=True))


def _solve(matrix, columns):
    """Eliminate a symmetric positive definite reference with rational arithmetic."""
    n = len(matrix)
    a = [list(row) for row in matrix]
    rhs = [list(col) for col in columns]
    for i in range(n):
        if a[i][i] <= 0:
            raise ValueError("reference stiffness must be positive definite on free coordinates")
        for j in range(i+1,n):
            if not a[j][i]:
                continue
            ratio = a[j][i]/a[i][i]
            for k in range(i+1,n):
                if a[i][k]:
                    a[j][k] -= ratio*a[i][k]
            for col in rhs:
                col[j] -= ratio*col[i]
    for col in rhs:
        for i in reversed(range(n)):
            col[i] = (col[i]-_dot(a[i][i+1:], col[i+1:]))/a[i][i]
    return [tuple(col) for col in rhs]


def decompose(reference_N_m, reference_N, stored_N_m, stored_N, displacement_m):
    """Attribute computed minus exact displacement on the same reduced free basis.

    Inputs are dense row iterables and 1-D vectors. Pass exact Fraction values
    for ideal decimal data. Float entries retain their represented binary values.
    Returns signed tuples of Fractions. Intended for small diagnostic cases.
    """
    u = tuple(map(_number, displacement_m))
    n = len(u)

    def vector(row):
        values = tuple(map(_number, row))
        if not n or len(values) != n:
            raise ValueError("expected one entry per free coordinate")
        return values

    a, k = (tuple(map(vector, rows)) for rows in (reference_N_m, stored_N_m))
    if len(a) != n or len(k) != n:
        raise ValueError("expected square matrices on the free coordinates")
    if a != tuple(zip(*a)):
        raise ValueError("reference stiffness must be symmetric")
    b, f = vector(reference_N), vector(stored_N)
    terms = {"stiffness": [], "load": [], "solve": []}
    for i, row in enumerate(k):
        applied = _dot(row, u)
        terms["stiffness"].append(_dot(a[i],u)-applied)
        terms["load"].append(f[i]-b[i])
        terms["solve"].append(applied-f[i])
    corrections = _solve(a, terms.values())
    return dict(force_terms_N={key: tuple(value) for key, value in terms.items()},
                displacement_terms_m=dict(zip(terms,corrections)),
                error_m=tuple(map(sum, zip(*corrections))))
