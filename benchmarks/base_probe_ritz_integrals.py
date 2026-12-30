"""Recheck fixed-patch Ritz modes against analytic Legendre integrals."""
import argparse
import json
from fractions import Fraction

import numpy as np
from scipy.linalg import eigh

from os_physics.sensor_log import acceleration_drive
from .base_probe_mesh import case
from .base_probe_ritz import assemble, product, trace
from .base_probe_ritz_defect import defects


def line(degree, tenths, clamp):
    i, j = np.indices((degree+1, degree+1))
    length = np.longdouble(tenths)/10
    m = np.diag(length/(2*np.arange(degree+1)+1))
    # Integral P_i' P_j on [-1,1] is two for i>j with odd difference.
    b = 2*((i > j) & ((i-j) % 2 == 1))
    k = np.minimum(i, j)
    s = (2/length)*k*(k+1)*((i-j) % 2 == 0)
    basis = np.eye(degree+1, dtype=np.longdouble)
    if clamp:
        basis = basis[:, :-1]+basis[:, 1:]
    return [basis.T @ a @ basis for a in (m, s, b)], m[0] @ basis


def patch_rational(p, left, right):
    # Exact rational Legendre means for rational endpoints on [-1, 1].
    def values(x):
        P = [Fraction(1), x]
        for j in range(1, p+1):
            P.append(((2*j+1)*x*P[-1]-j*P[-2])/(j+1))
        return P

    a, b = values(left), values(right)
    averages = [Fraction(1)]+[(b[j+1]-b[j-1]-a[j+1]+a[j-1])/((2*j+1)*(right-left))
                            for j in range(1, p+1)]
    return averages


def patch(p, left, right):
    return np.array([np.longdouble(x.numerator)/x.denominator for x in patch_rational(p, left, right)])


def analytic(p, *, axial=None):
    axial = 2*p if axial is None else axial
    lines, loads = zip(line(axial, 2, True), line(p, 1, False), line(p, 1, False))

    def gram(i, j):
        return product(*(g[1] if i == j == d else g[2] if i == d else
                         g[2].T if j == d else g[0] for d, g in enumerate(lines)))

    laplace = sum(gram(i, i) for i in range(3))
    K = 480000*np.block([[gram(i, j)+gram(j, i)+(laplace if i == j else 0.)
                          for j in range(3)] for i in range(3)])
    M = 1200*np.kron(np.eye(3), gram(None, None))
    load = 1200*np.kron(np.eye(3), product(*loads)[:, None])
    read = np.kron([0., 0., 1.], product(np.full(axial, 2.), patch(p, Fraction(2, 5), Fraction(4, 5)),
                                         patch(p, Fraction(0), Fraction(2, 5))))
    return M, K, load, read


def study(p):
    M, K, load = assemble(p)
    square, modes = eigh(K, M)
    y, z = [trace(p, a, b, a, b, 0.)[0] for a, b in ((.07, .09), (.05, .07))]
    read = np.kron([0., 0., 1.], product(np.full(2*p, 2.), y, z))
    m, k, f, r = analytic(p)
    data = case([2, 1, 1], "")
    drive = acceleration_drive(data["times_s"], data["acceleration_logs"], 3)
    acc = -np.asarray(drive["support_m_s2"])
    report = defects(m, k, r, f @ acc.T, np.asarray(drive["times_s"]), square, modes,
                     data["stiffness_s"], acc @ load.T @ modes, read @ modes)
    return dict(p=p, dofs=len(square), max_mass_kg=float(abs(m-M).max()),
                max_stiffness_N_m=float(abs(k-K).max()), max_load_kg=float(abs(f-load).max()),
                max_patch_weight=float(abs(r-read).max()), **report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degrees", nargs="+", type=int, default=[2, 3, 4])
    for p in parser.parse_args().degrees:
        try:
            row = study(p)
        except (ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
            row = dict(p=p, unresolved=str(exc))
        print(json.dumps(row, allow_nan=False), flush=True)
