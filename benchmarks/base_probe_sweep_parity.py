"""Reflection-restricted Legendre blocks for translated-aperture contrasts."""
import argparse
from fractions import Fraction
import json

import numpy as np
from scipy.linalg import block_diag, eigh

from .base_probe_residues import ramp
from .base_probe_ritz import product
from .base_probe_ritz_clock import allowances
from .base_probe_ritz_integrals import line, patch_rational


def graded_mean(p, left, right):
    """Exact mean with density rising from zero to twice uniform."""
    means = patch_rational(p+1, left, right)
    values = []
    for j in range(p+1):
        first = ((j+1)*means[j+1]+j*means[j-1])/(2*j+1)
        values.append(2*(first-left*means[j])/(right-left))
    return values


def block(p, direction, axial):
    """Retain the joint y and z parity of one polar-vector base load."""
    if direction not in (0, 2) or min(p, axial) < 1:
        raise ValueError("choose x or z forcing and positive polynomial degree")
    factors, _ = zip(line(axial, 2, True), line(p, 1, False), line(p, 1, False))
    indices = [[np.arange(axial)]+[np.arange(int((d == i) != (d == direction)), p+1, 2)
                                  for d in (1, 2)] for i in range(3)]

    def gram(row, col, i=None, j=None):
        pieces = []
        for d, operators in enumerate(factors):
            m, k, b = operators
            source = k if i == j == d else b if d == i else b.T if d == j else m
            pieces.append(source[np.ix_(indices[row][d], indices[col][d])].astype(float))
        return product(*pieces)

    def local(i, j):
        matrix = gram(i, j, i, j)+gram(i, j, j, i)
        if i == j:
            matrix += sum(gram(i, j, d, d) for d in range(3))
        return matrix

    stiffness = 480000*np.block([[local(i, j) for j in range(3)] for i in range(3)])
    mass = 1200*block_diag(*(gram(i, i) for i in range(3)))
    sizes = [int(np.prod(list(map(len, row)))) for row in indices]
    load = np.zeros(len(mass))
    load[sum(sizes[:direction])] = 2.4
    low = graded_mean(p, Fraction(-4, 5), Fraction(-2, 5))
    high = graded_mean(p, Fraction(2, 5), Fraction(4, 5))
    # Subtract in exact arithmetic before rounding the small difference.
    dyz = np.array([[float(high[j]*low[k]-low[j]*high[k]) for k in indices[2][2]]
                    for j in indices[2][1]])
    contrast = np.zeros(len(mass))
    contrast[-sizes[-1]:] = np.tile(2*dyz.ravel(), axial)
    return mass, stiffness, load, contrast


def response(p, direction, axial, offsets):
    mass, stiffness, load, contrast = block(p, direction, axial)
    square, modes = eigh(stiffness, mass)
    projection = contrast @ modes
    if direction == 0:
        times, peak = [0., .011, .04], -.2
    else:
        times, peak = [0., .007, .02], 1.
    force = -np.outer([0., peak, 0.], load @ modes)
    slopes = np.diff(force, axis=0)/np.diff(times)[:, None]
    jumps = [slopes[0], slopes[1]-slopes[0], -slopes[1]]
    edges = np.array([.002, .009, .03, .04])
    shifted = offsets[:, None]+edges
    area = np.zeros(shifted.size)
    for t, jump in zip(times, jumps, strict=True):
        values = ramp(np.maximum(shifted.ravel()-t, 0.), square, 20+.0001*square, .005)
        area += values @ (projection*jump)
    means = np.diff(area.reshape(shifted.shape))/np.diff(edges)
    margin = allowances(square, projection, force, np.diff(edges), np.diff(offsets).max()).sum(1)
    return means, margin, len(square)


def study(p, cells=32, axial=None):
    if type(cells) is not int or cells < 1:
        raise ValueError("positive delay cell count required")
    axial = 2*p if axial is None else axial
    offsets = np.linspace(-50.e-6, 50.e-6, cells+1)
    x, a, nx = response(p, 0, axial, offsets)
    z, b, nz = response(p, 2, axial, offsets)
    combined = x+z

    def bounds(values, margin):
        return np.stack([values.min(0)-margin, values.max(0)+margin], axis=1).tolist()

    return dict(degree=[axial, p, p], count_x=nx, count_z=nz, cells=cells,
                x_drive_m=bounds(x, a), z_drive_m=bounds(z, b),
                combined_m=bounds(combined, a+b),
                endpoint_samples_m=combined[[0, -1]].tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degrees", type=int, nargs="+", default=[5, 6, 7, 8])
    parser.add_argument("--axial", type=int)
    parser.add_argument("--cells", type=int, default=32)
    args = parser.parse_args()
    for p in args.degrees:
        print(json.dumps(study(p, args.cells, args.axial), allow_nan=False), flush=True)
