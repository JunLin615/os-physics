"""Central-clock A−B means on five gates with points or square apertures."""
from functools import partial
import json

import numpy as np

from .base_probe_brick_path import brick
from .base_probe_ritz import product
from .base_probe_signed_space import gate_means, point, spectra


def square(p, vertex, axis, *, width_mm):
    """Average Legendre polynomials exactly in degree by product quadrature."""
    if width_mm == 0:
        return point(p, vertex, axis)
    nodes, weights = np.polynomial.legendre.leggauss(p+1)
    factors = [np.full(2*p, 2.)]
    for c in vertex:
        if not 0 < width_mm <= 2*min(c, 100-c):
            raise ValueError("square must be fully on the face")
        x = c/50-1+width_mm/100*nodes
        factors.append(weights @ np.polynomial.legendre.legvander(x, p)/2)
    return np.kron(axis, product(*factors))


def study(space, resolution):
    def measure(width):
        if space == "Ritz":
            method = partial(spectra, read=partial(square, width_mm=width))
        elif space == "Q2":
            method = partial(brick, width_mm=width)
        else:
            raise ValueError("select Ritz or Q2")
        return gate_means(resolution, method)

    a, b = measure(0), measure(4)
    return dict(space=space, resolution=resolution, point=a, square_4mm=b,
                square_minus_point_pm=[x-y for x, y in
                                       zip(b["means_pm"], a["means_pm"], strict=True)])


if __name__ == "__main__":
    for name, k in (("Q2", 1), ("Q2", 2), ("Ritz", 3), ("Ritz", 4)):
        print(json.dumps(study(name, k), allow_nan=False), flush=True)
