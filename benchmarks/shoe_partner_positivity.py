"""Can omitted modes alone restore a nonnegative terminal temperature contrast?"""
import argparse
from fractions import Fraction
from math import isqrt, nextafter, sqrt
import json

import numpy as np
from scipy.linalg import toeplitz

from .shoe_partner_cosine import study as cosine


def witness(coefficients):
    """Test the supplied binary64 moments against a nonnegative squared mask.

    For x = y/L in [0,1], let P(x) = sum_j v_j exp(i pi j x).
    The weight |P|² uses only the retained cosine coefficients. An
    eigenvector selects a candidate. Re-evaluate with integer weights
    and a rational enclosure of sqrt(2) to check its sign.
    """
    c = np.asarray(coefficients, dtype=float)
    if c.ndim != 1 or not c.size or not np.isfinite(c).all():
        raise ValueError("finite vector including the mean required")
    eig, V = np.linalg.eigh(toeplitz(np.r_[c[0], c[1:]/sqrt(2)]))
    v = [round(float(x)*2**40) for x in V[:, 0]]
    r = [sum(a*b for a, b in zip(v, v[k:])) for k in range(len(v))]
    a = Fraction(float(c[0]))*r[0]
    b = sum(Fraction(float(x))*z for x, z in zip(c[1:], r[1:], strict=True))
    unit = 10**36
    lower = isqrt(2*unit**2)
    high = a+b*Fraction(lower+int(b > 0), unit)
    low = a+b*Fraction(lower+int(b < 0), unit)
    # Cauchy-Schwarz on the vector of retained moments. Round up
    # the Euclidean norm of the mask in the orthonormal basis.
    norm = isqrt(r[0]**2+2*sum(z*z for z in r[1:]))+1
    return dict(modes=len(v), mask=v, min_eigenvalue_K=float(eig[0]),
                mask_average_K=float((low+high)/(2*r[0])),
                excludes_nonnegative=high < 0,
                retained_rms_floor_K=nextafter(float(max(0, -high)/norm), 0.),
                negative_mean_floor_K=nextafter(float(max(0, -high)/sum(map(abs, v))**2), 0.))


def inspect(data):
    n = data["modes_per_body"]
    v = np.array(data["reset_minus_carried"]["end_modal_K"]).reshape(2, n)
    counts = sorted({n, *(2**j for j in range(n.bit_length()))})
    return dict(modes_per_body=n, bins_after_ramp=data["bins_after_ramp"],
                shoe=[witness(v[0, :m]) for m in counts],
                sheet=[witness(v[1, :m]) for m in counts])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--count", type=int, default=32)
    parser.add_argument("--bins", type=int, default=128)
    parser.add_argument("--read", help="inspect saved shoe_partner_cosine output")
    args = parser.parse_args()
    if args.read:
        with open(args.read, encoding="utf-8") as stream:
            result = json.load(stream)
    else:
        result = cosine(args.count, args.bins)
    print(json.dumps(inspect(result), allow_nan=False))
