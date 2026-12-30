"""Independent polynomial displacement estimates for a partially supported end."""
import argparse
import json

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import cho_factor, cho_solve

from benchmarks.stop_ritz import MODEL, W, K
from os_physics._guide_ritz import basis, elasticity


def _gram(p, left, right):
    x, w = leggauss(p+1)
    phi = basis(left+(x+1)*(right-left)/2, p)[0]
    return phi.T @ (phi*(w*W*(right-left)/4)[:, None])


def response(p, guide, band, skew_m):
    """Responses at both end components, prior to contact."""
    bounds = {"full": (-1., 1.), "lower": (-1., 0.), "upper": (0., 1.)}
    if band not in bounds or not 0. < guide < np.inf:
        raise ValueError("positive guide stiffness and full, lower or upper band required")
    bulk, (ix, iy, iz) = elasticity(p, MODEL)
    x, y = ix[1].ravel(), iy[1].ravel()
    free = np.setdiff1d(np.arange(len(bulk)), np.r_[ix[0].ravel(), iz[:, :, 0].ravel()])
    spring = guide*np.kron(_gram(p, -1., 1.), _gram(p, *bounds[band]))
    bulk[np.ix_(y, y)] += spring
    backing = np.zeros((p+1, p+1))
    backing[:2, :2] = [-skew_m/2, skew_m/2]
    end = np.r_[x, y]
    rhs = np.zeros((len(bulk), 1+len(end)))
    rhs[y, 0] = spring @ backing.ravel()
    rhs[end, 1:] = np.eye(len(end))
    solution = cho_solve(cho_factor(bulk[np.ix_(free, free)]), rhs[free])
    return solution[np.searchsorted(free, end)]


def study(degree=4, guide=5e14, band="full", skew_nm=-.25, load_N=.5,
          face_order=16, time_order=24, iterations=80):
    if any(type(i) is not int or i < 1 for i in (degree, face_order, time_order, iterations)) or face_order <= degree:
        raise ValueError("positive counts and face order above displacement degree required")
    result = response(degree, guide, band, skew_nm*1.e-9)
    x, w = leggauss(face_order)
    phi = basis(x, degree)[0]
    trace = np.kron(phi, phi)
    area = np.kron(w, w)*W**2/4
    y, z = [v.ravel() for v in np.meshgrid((x+1)/2, (x+1)/2, indexing="ij")]
    force = trace.T @ (4*load_N*y*z*area/W**2)
    motion = np.hstack([MODEL.nx*trace, MODEL.ny*trace])
    peak = MODEL.peak+motion @ (result[:, 0]+result[:, 1:1+len(force)] @ force)
    half = np.sqrt(max(0., peak.max())/MODEL.fall)
    if half > 4.375:
        raise ValueError("sampled pulse outside symmetric window")
    points, weights = leggauss(time_order)
    free = peak[:, None]-MODEL.fall*(.5*half*(1.+points))**2
    # Bound the step size with the nonzero spectrum of the sampled compliance.
    c = result[:, 1:]
    root = np.linalg.cholesky(c)
    factor = (motion @ root)*np.sqrt(K*area[:, None])
    rho = np.linalg.eigvalsh(factor.T @ factor)[-1]
    step = 2/(2+rho)
    weighted = motion.T*area

    def apply(q):
        return K*(motion @ (c @ (weighted @ q)))

    q = np.zeros_like(free)
    for _ in range(iterations):
        q = np.maximum(0., q+step*(K*free-q-apply(q)))
    pressure = np.maximum(0., K*free-apply(q))
    radius = np.sqrt(area @ apply(pressure-q)**2)
    probes = np.stack([np.ones_like(z), W*(y-.5), W*(z-.5)])
    moments = (probes*area) @ pressure @ (half*weights)
    error = np.sqrt(probes**2 @ area)*(radius @ (half*weights))
    return dict(degree=degree, guide_N_m3=guide, band=band, iterations=iterations,
                face_order=face_order, time_order=time_order, rho=float(rho),
                impulse_N_s=float(moments[0]), centered_moments_N_m_s=moments[1:].tolist(),
                iteration_error_N_s=float(error[0]), iteration_moment_error_N_m_s=error[1:].tolist(),
                offset_m=(moments[1:]/moments[0]).tolist() if moments[0] else None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--band", choices=["full", "upper", "lower"], default="full")
    parser.add_argument("--guide", type=float, default=5e14)
    parser.add_argument("--degree", type=int, nargs="+", default=[2, 4, 6])
    parser.add_argument("--face-order", type=int, default=16)
    parser.add_argument("--time-order", type=int, default=24)
    parser.add_argument("--iterations", type=int, default=80)
    options = vars(parser.parse_args())
    for degree in options.pop("degree"):
        print(json.dumps(study(degree=degree, **options), allow_nan=False))
