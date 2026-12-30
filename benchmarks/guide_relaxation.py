"""Nested axial and transverse restrictions of the cubic coupon."""
import argparse
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
import json
import numpy as np

from os_physics.elastic_roundoff import _solve, _dot
from .guide_pixel_feedback import L, W, E, F, K, equilibrium
from .guide_ritz_errors import reference


@lru_cache(maxsize=6)
def condensed(axial, transverse):
    """Eliminate every retained coordinate except the loaded axial end trace."""
    if axial not in (1, 2, 3) or transverse not in (0, 1, 2, 3):
        raise ValueError("use axial orders 1 through 3 and transverse 0 through 3")
    matrix, _ = reference(L, W, E)
    x, y, z = np.arange(len(matrix)).reshape(3, 4, 4, 4)
    w = axial+1
    t = transverse+1
    end = x[1, :w, :w].ravel()
    interior = list(x[2:w, :w, :w].ravel())
    if transverse:
        # y fixed at x=L, z fixed at z=0, x fixed at x=0.
        interior.extend(y[[0, *range(2, t)], :t, :t].ravel())
        interior.extend(z[:t, :t, 1:t].ravel())
    direct = matrix[np.ix_(end, end)]
    if interior:
        cross = matrix[np.ix_(end, interior)]
        extensions = _solve(matrix[np.ix_(interior, interior)], cross)
        direct -= np.array([[_dot(row, col) for col in extensions] for row in cross])
    return tuple(map(tuple, direct)), len(end)+len(interior)


def system(n, bias, slope, axial, transverse):
    if type(n) is not int or n < 1:
        raise ValueError("positive integer pixel count required")
    stiffness, count = condensed(axial, transverse)
    # Integrate 1, 2s-1 against each trace function on [0,1].
    mean = [Q(1, 2), Q(1, 2), Q(-1), Q()]
    moment = [Q(-1, 6), Q(1, 6), Q(), Q(-1, 3)]
    pairs = list(product(range(axial+1), repeat=2))
    loads = [F*(bias*mean[i]+slope*moment[i])*mean[j] for i, j in pairs]

    def average(k):
        a, b = Q(k, n), Q(k+1, n)
        mid = (a+b)/2
        square = (a*a+a*b+b*b)/3
        cube = (a+b)*(a*a+b*b)/4
        return 1-mid, mid, 6*(square-mid), 10*mid-30*square+20*cube

    hats = [average(k) for k in range(n)]
    rows = [[s*u[i]*v[j] for i, j in pairs] for s in (1, -1) for u in hats for v in hats]
    return count, dict(stiffness_N_m=stiffness, load_N=loads, normals=rows,
                       gaps_m=[F*L/(E*W**2)]*len(rows), springs_N_m=[K*W**2/n**2]*len(rows))


def study(n, bias, slope, axial, transverse):
    count, data = system(n, bias, slope, axial, transverse)
    return dict(axial=axial, transverse=transverse, coordinates=count,
                **equilibrium(data, n, bias, slope, axial+1))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pixels", nargs="+", type=int, default=[8, 16])
    options = parser.parse_args()
    print(json.dumps([study(n, a, b, i, j) for n in options.pixels
                      for i, j in ((1, 0), (1, 1), (2, 1), (2, 2), (3, 2), (3, 3))
                      for a, b in ((1, 0), (1, 1), (0, 16), (0, -16))], default=str))
