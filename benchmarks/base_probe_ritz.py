"""Global Legendre Rayleigh-Ritz check for a fixed tip patch and filtered base pulse."""
import argparse
import json

import numpy as np
from numpy.polynomial.legendre import leggauss, legder, legvander
from scipy.linalg import eigh

from os_physics.base_response import _check_count
from os_physics.sensor_log import acceleration_drive
from .base_hex import footprint
from .base_probe_mesh import case
from .base_sync import _propagate


def product(x, y, z):
    return np.kron(x, np.kron(y, z))


def assemble(p):
    """Degree 2p along the beam, p on the cross section. Clamp x=0 strongly."""
    if type(p) is not int or p < 1:
        raise ValueError("positive integer degree required")
    factors, loads = [], []
    for axis, (degree, length) in enumerate(((2*p, .2), (p, .1), (p, .1))):
        t, w = leggauss(degree+1)
        w *= length/2
        eye = np.eye(degree+1)
        # P_j + P_{j+1} vanishes at the left endpoint.
        coeff = eye[:, :-1]+eye[:, 1:] if axis == 0 else eye
        values = legvander(t, degree) @ coeff
        deriv = legvander(t, degree-1) @ legder(coeff)*(2/length)
        loads.append(w @ values)
        factors.append((values, deriv, w))

    return forms(factors, loads)


def forms(factors, loads):
    """Tensor mass, elastic and inertial blocks for the synthetic support."""
    def gram(i, j):
        return product(*(pair[int(k == i)].T @ (pair[2][:, None]*pair[int(k == j)])
                         for k, pair in enumerate(factors)))

    # Isotropic weak form with lambda = mu = 480 kPa.
    laplace = sum(gram(i, i) for i in range(3))
    stiffness = 480000*np.block([[gram(i, j)+gram(j, i)+(laplace if i == j else 0.)
                                 for j in range(3)] for i in range(3)])
    return (1200*np.kron(np.eye(3), gram(None, None)), stiffness,
            1200*np.kron(np.eye(3), product(*loads)[:, None]))


def trace(p, a, b, lo, hi, slope):
    """Linear sensitivity 1+slope*t in requested coordinates, before clipping."""
    if not -1 <= slope <= 1:
        raise ValueError("normalized sensitivity slope must be in [-1,1]")
    t, w = leggauss(p+1)
    x = (a+b+(b-a)*t)/2
    w *= 1+slope*((x-lo)-(hi-x))/(hi-lo)
    coverage = (b-a)/(hi-lo)*(1+slope*((a-lo)-(hi-b))/(hi-lo))
    return w @ legvander(20*x-1, p)/w.sum(), float(coverage)


def problem(p, bounds, slopes, *, defect=False, return_modes=False):
    patch = footprint(bounds, allow_partial=True)
    a, b, c, d = patch["active_m"]
    sy, sz = slopes
    mass, stiffness, load = assemble(p)
    y, fy = trace(p, a, b, *bounds[:2], sy)
    z, fz = trace(p, c, d, *bounds[2:], sz)
    read = np.kron([0., 0., 1.], product(np.full(2*p, 2.), y, z))
    square, modes = eigh(stiffness, mass)
    if square[0] <= 0:
        raise ArithmeticError("nonpositive Ritz eigenvalue")
    data = case([2, 1, 1], "")
    probe = data["relative_probes"]["side"]
    windows = np.asarray(probe["windows_s"])
    drive = acceleration_drive(data["times_s"], data["acceleration_logs"], 3)
    force = -np.asarray(drive["support_m_s2"]) @ load.T @ modes
    decay = data["mass_per_s"]+data["stiffness_s"]*square
    projection = read @ modes

    meta = dict(degree=[2*p, p, p], count=len(square), first_Hz=float(np.sqrt(square[0])/(2*np.pi)),
                patch=patch, slopes=list(slopes), sensitivity_coverage=fy*fz,
                windows_s=windows.tolist())
    if defect:
        if tuple(bounds) != (.07, .09, .05, .07) or tuple(slopes) != (0., 0.):
            raise ValueError("analytic defect requires the fixed uniform reference patch")
        from .base_probe_ritz_integrals import analytic
        from .base_probe_ritz_defect import defects
        m, k, f, r = analytic(p)
        actual = -f @ np.asarray(drive["support_m_s2"]).T
        meta["defect"] = defects(m, k, r, actual, np.asarray(drive["times_s"]), square, modes,
                                 data["stiffness_s"], force, projection)
    result = meta, square, projection, force, np.array(drive["times_s"]), decay, probe["readout"]["tau_s"]
    return (*result, modes) if return_modes else result


def study(p, counts=(1, 8, 9), bounds=(.07, .09, .05, .07), slopes=(0., 0.)):
    meta, square, projection, force, times, decay, tau = problem(p, bounds, slopes)
    windows = np.asarray(meta["windows_s"])

    def means(n):
        area = _propagate(square[:n], projection[:n], force[:, :n], times,
                          windows.ravel(), decay[:n], tau, False,
                          integrate=True)
        return (np.diff(area.reshape(windows.shape))/np.diff(windows))[:, 0]

    full = means(len(square))
    trials = []
    for n in counts:
        row = dict(count=n)
        trials.append(row)
        try:
            _check_count(n, square)
        except ValueError as exc:
            row["unresolved"] = str(exc)
            continue
        predicted = means(n)
        row.update(predicted_m=predicted.tolist(), reduced_minus_full_m=(predicted-full).tolist())
    return dict(meta, predicted_m=full.tolist(), trials=trials)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degrees", nargs="+", type=int, default=[2, 3, 4, 5])
    parser.add_argument("--counts", nargs="+", type=int, default=[1, 8, 9])
    parser.add_argument("--slopes", nargs=2, type=float, default=[0., 0.])
    parser.add_argument("--bounds", nargs=4, type=float, default=[.07, .09, .05, .07])
    args = parser.parse_args()
    for p in args.degrees:
        print(json.dumps(study(p, args.counts, args.bounds, args.slopes), allow_nan=False))
