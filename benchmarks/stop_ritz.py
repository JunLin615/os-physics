"""Independent Legendre displacement approximation on the reversing coupon."""
import argparse
from functools import reduce
import json

import numpy as np
from numpy.polynomial import legendre
from scipy.linalg import cho_factor, cho_solve


L, W, E, K = .02, .01, 70.e9, 5.e12
CONTRACTION = .6**2*K*L/E


def basis(x, p):
    """Endpoint functions and interior bubbles on [-1,1]."""
    coeff = np.eye(p+1)
    coeff[:2, :2] = [[.5, .5], [-.5, .5]]
    for j in range(2, p+1):
        coeff[j-2, j] = -1.
    values = legendre.legvander(x, p)
    return values @ coeff, values[:, :-1] @ legendre.legder(coeff)


def responses(p, skew_nm, *, volume=False):
    """Free axial trace under guide motion and unit axial trace test loads."""
    x, w = legendre.leggauss(p+1)
    shape, gradient = basis(x, p)
    lines = [(shape, 2/h*gradient, w*h/2) for h in (L, W, W)]

    def gram(i, j):
        return reduce(np.kron, (line[int(axis == i)].T @ (line[2][:, None]*line[int(axis == j)])
                                for axis, line in enumerate(lines)))

    # At Poisson ratio zero the bilinear form is E times strain:strain.
    g = [[gram(i, j) for j in range(3)] for i in range(3)]
    laplace = sum(g[i][i] for i in range(3))
    bulk = .5*E*np.block([[g[j][i]+(laplace if i == j else 0.) for j in range(3)]
                          for i in range(3)])
    ix, iy, iz = np.arange(len(bulk)).reshape((3, p+1, p+1, p+1))
    fixed = np.concatenate([ix[0].ravel(), iy[1].ravel(), iz[:, :, 0].ravel()])
    free = np.setdiff1d(np.arange(len(bulk)), fixed)
    u = np.zeros(len(bulk))
    u[iy[1, :2, :2]] = np.array([-.5, .5])*skew_nm*1.e-9
    right = ix[1].ravel()
    rhs = np.zeros((len(bulk), len(right)+1))
    rhs[:, 0] = -bulk @ u
    rhs[right, np.arange(len(right))+1] = 1.
    solution = cho_solve(cho_factor(bulk[np.ix_(free, free)]), rhs[free])
    if volume:
        coefficients = np.zeros_like(rhs)
        coefficients[free] = solution
        coefficients[:, 0] += u
        return coefficients, right
    return solution[np.searchsorted(free, right)]


def study(degree=3, face_order=16, time_order=32, skew_nm=-.25, load_N=.5, iterations=48):
    if (any(type(n) is not int or n < 1 for n in (degree, face_order, time_order, iterations))
            or face_order <= degree):
        raise ValueError("positive counts and face order above displacement degree required")
    response = responses(degree, skew_nm)
    x, w = legendre.leggauss(face_order)
    phi = basis(x, degree)[0]
    trace = np.kron(phi, phi)
    area = np.kron(w, w)*W**2/4
    y, z = np.meshgrid((x+1)/2, (x+1)/2, indexing="ij")
    y, z = y.ravel(), z.ravel()
    force = trace.T @ (4*load_N/W**2*y*z*area)
    compliance = response[:, 1:]
    axial = trace @ (response[:, 0]+compliance @ force)
    peak = 1.5e-9+.6*axial+.8*skew_nm*1.e-9*(z-.5)
    # This window covers the sampled pressure model only.
    half = float(np.sqrt(max(0., peak.max())/24.e-9))
    if half > 4.375:
        raise ValueError("pulse extends outside symmetric time range")
    q, weights = legendre.leggauss(time_order)
    dt = .5*half*(1+q)
    free = peak[:, None]-24.e-9*dt**2
    pressure = np.zeros_like(free)
    weighted = trace.T*area
    for _ in range(iterations):
        before = pressure
        motion = trace @ (compliance @ (weighted @ pressure))
        pressure = K*np.maximum(0., free-.6**2*motion)
    difference = np.sqrt(area @ (pressure-before)**2)
    radius = CONTRACTION/(1-CONTRACTION)*difference
    observations = np.stack([np.ones_like(z), W*(y-.5), W*(z-.5)])
    moments = (observations*area) @ pressure @ (half*weights)
    error = np.sqrt(observations**2 @ area)*(radius @ (half*weights))
    return dict(degree=degree, face_order=face_order, time_order=time_order,
                skew_nm=skew_nm, load_N=load_N, iterations=iterations, half_s=half,
                impulse_N_s=float(moments[0]), centered_moments_N_m_s=moments[1:].tolist(),
                iteration_error_N_s=float(error[0]), iteration_moment_error_N_m_s=error[1:].tolist(),
                offset_m=(moments[1:]/moments[0]).tolist() if moments[0] else None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degree", nargs="+", type=int, default=[1, 2, 3, 4])
    parser.add_argument("--face-order", type=int, default=16)
    parser.add_argument("--time-order", type=int, default=32)
    parser.add_argument("--skew-nm", type=float, default=-.25)
    parser.add_argument("--load-N", type=float, default=.5)
    parser.add_argument("--iterations", type=int, default=48)
    settings = vars(parser.parse_args())
    for degree in settings.pop("degree"):
        print(json.dumps(study(degree=degree, **settings), allow_nan=False))
