"""Translate modal equation defects into fixed-patch displacement allowances."""
import argparse
import json

import numpy as np
from scipy.linalg import cholesky, eigh, solve_triangular

from os_physics.sensor_log import acceleration_drive
from .base_probe_mesh import case
from .base_probe_ritz import assemble, product, trace


def defects(M, K, read, force, times, square, modes, beta, modal_force, projection):
    """Energy estimate for the exact oscillator response with supplied modal data."""
    if (np.any(square <= 0.) or beta < 0. or np.any(np.diff(times) <= 0.)
            or not np.isfinite(square).all()):
        raise ValueError("need positive eigenvalues, nonnegative damping and increasing times")
    # Recompute cancellation-prone products in extended precision.
    B = modes.astype(np.longdouble)
    MB = M @ B
    R = K @ B-MB*square
    missing = force-MB @ modal_force.T
    dual = cholesky(M.astype(float, copy=False), lower=True)

    def norm(columns):
        return np.linalg.norm(solve_triangular(dual, columns.astype(float), lower=True), axis=0)

    # A unit step is a static displacement plus a decaying homogeneous
    # solution. Superposition against the input variation bounds q and q'.
    variation = abs(modal_force[0])+abs(np.diff(modal_force, axis=0)).sum(axis=0)
    q = 2*variation/square
    velocity = variation/np.sqrt(square)
    residual = norm(R) @ (q+beta*velocity)
    # Piecewise linear forcing has convex dual norm on each interval.
    knot = norm(missing)
    impulse = np.diff(times) @ ((knot[1:]+knot[:-1])/2)
    elastic = cholesky(K.astype(float, copy=False), lower=True)
    compliance = np.linalg.norm(solve_triangular(elastic, read.astype(float, copy=False), lower=True))
    projection_error = abs(read @ B-projection) @ q
    force_term = compliance*impulse
    mode_term = compliance*residual*(times[-1]-times[0])
    return dict(force_m=float(force_term), modes_m=float(mode_term),
                projection_m=float(projection_error),
                estimate_m=float(force_term+mode_term+projection_error))


def study(p):
    M, K, load = assemble(p)
    square, modes = eigh(K, M)
    # Match the lower triangles consumed by eigh and Cholesky.
    M = np.tril(M)+np.tril(M, -1).T
    K = np.tril(K)+np.tril(K, -1).T
    y, z = [trace(p, a, b, a, b, 0.)[0] for a, b in ((.07, .09), (.05, .07))]
    read = np.kron([0., 0., 1.], product(np.full(2*p, 2.), y, z))
    data = case([2, 1, 1], "")
    drive = acceleration_drive(data["times_s"], data["acceleration_logs"], 3)
    times = np.asarray(drive["times_s"])
    force = -np.asarray(drive["support_m_s2"]) @ load.T
    return dict(p=p, dofs=len(square), mantissa_bits=int(np.finfo(np.longdouble).nmant+1),
                **defects(M, K, read, force.T, times, square, modes,
                          data["stiffness_s"], force @ modes, read @ modes))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degrees", nargs="+", type=int, default=[2, 3, 4])
    for p in parser.parse_args().degrees:
        try:
            row = study(p)
        except (ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
            row = dict(p=p, unresolved=str(exc))
        print(json.dumps(row, allow_nan=False), flush=True)
