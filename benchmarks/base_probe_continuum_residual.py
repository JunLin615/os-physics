"""Dynamic spatial defect of a conforming beam trial with free-face equilibrium."""
import argparse
import json

import numpy as np
from numpy.polynomial.legendre import legder, leggauss, legint
from scipy.linalg import cho_factor, cho_solve, expm

from .base_probe_mesh import case
from .base_probe_ritz import assemble
from .base_probe_ritz_integrals import analytic
from .base_probe_tiles import solve
from os_physics.sensor_log import acceleration_drive


def derivative(field, axis):
    return legder(field, scl=(10, 20, 20)[axis], axis=axis)


def balance(body):
    """Legendre coefficients of a symmetric stress with -div S = body."""
    shape = tuple(n+2 for n in body.shape[1:4])+body.shape[4:]
    stress = np.zeros((3, 3)+shape)

    def add(i, j, field):
        stress[i, j][tuple(slice(n) for n in field.shape)] += field

    def axial(field):
        return legint(field, lbnd=1, scl=-.1, axis=0)

    add(0, 0, axial(body[0]))
    for i in (1, 2):
        # Redistribute transverse load onto 1-P2, zero at both faces.
        mean = np.take(body[i], [0], axis=i)
        profile = np.zeros_like(body[i])
        for k, sign in ((0, 1), (2, -1)):
            index = [slice(None)]*profile.ndim
            index[i] = slice(k, k+1)
            profile[tuple(index)] = sign*mean
        add(i, i, legint(body[i]-profile, lbnd=-1, scl=-.05, axis=i))
        shear = axial(profile)
        add(0, i, shear)
        add(i, 0, shear)
        add(0, 0, axial(derivative(shear, i)))
    return stress


def field(p, values):
    reshaped = values.reshape(3, 2*p, p+1, p+1, -1)
    result = np.zeros((3, 2*p+1, p+1, p+1, reshaped.shape[-1]))
    result[:, 1:] += reshaped
    result[:, :-1] += reshaped
    return result


def work(p, body, elastic):
    """Squared complementary norm of the stress discrepancy at each time."""
    stress = balance(body)
    u = field(p, elastic)
    for i in range(3):
        for j in range(3):
            grad = 480000*derivative(u[i], j)
            s = tuple(slice(n) for n in grad.shape)
            stress[i, j][s] -= grad
            stress[j, i][s] -= grad
            if i == j:
                for k in range(3):
                    stress[k, k][s] -= grad
    square = np.sum(stress**2, axis=(0, 1))-np.trace(stress)**2/5
    for length in (.2, .1, .1):
        square = np.tensordot(length/(2*np.arange(len(square))+1), square, axes=1)
    return square/960000


def exposures(h, tau, windows, disp, velocity, acceleration):
    """Propagate lag and integral alongside the local quadratic patch trial."""
    matrix = np.zeros((5, 5))
    matrix[0, 1] = matrix[3, 4] = 1
    matrix[1, 1:3] = [-1/tau, 1/tau]
    matrix[2, 3] = 1
    propagate = expm(h*matrix)[:2]
    area = [0.]
    lag = 0.
    for u, v, a in zip(disp, velocity, acceleration, strict=True):
        total, lag = propagate @ [area[-1], lag, u, v, a]
        area.append(total)
    indices = np.rint(np.asarray(windows)/h).astype(int)
    if not np.allclose(indices*h, windows, rtol=0., atol=1e-15):
        raise ValueError("windows must align with trial steps")
    return (np.diff(np.asarray(area)[indices])/np.diff(windows))[:, 0]


def trial(p, steps):
    if type(steps) is not int or steps < 1 or type(p) is not int or p < 2:
        raise ValueError("positive steps per ms and degree >= 2 required")
    data = case([2, 1, 1], "")
    drive = acceleration_drive(data["times_s"], data["acceleration_logs"], 3)
    alpha, beta = data["mass_per_s"], data["stiffness_s"]
    M, K, load = assemble(p)
    h = .001/steps
    times = np.arange(100*steps+1)*h
    acc = np.array([np.interp(times, drive["times_s"], x)
                    for x in np.asarray(drive["support_m_s2"]).T])
    u, v = midpoint(M, K, load, acc, alpha, beta, h)
    return data, h, acc, u, v


def midpoint(M, K, load, acc, alpha, beta, h):
    # Implicit midpoint supplies knots only. Reconstruct a C1 polynomial trial.
    system = cho_factor((1+h*alpha/2)*M+(h*beta/2+h*h/4)*K)
    u = np.zeros((len(M), acc.shape[1]))
    v = np.zeros_like(u)
    for k in range(acc.shape[1]-1):
        mid = cho_solve(system, M @ v[:, k]-h/2*(
            K @ u[:, k]+load @ (acc[:, k]+acc[:, k+1])/2))
        u[:, k+1] = u[:, k]+h*mid
        v[:, k+1] = 2*mid-v[:, k]
    return u, v


def study(p=2, steps=2, tiles=2, count=4):
    data, h, acc, u, v = trial(p, steps)
    compliance = solve(tiles, count)["approximate_m_N"]
    read = np.asarray(analytic(p)[3], dtype=float)
    alpha, beta = data["mass_per_s"], data["stiffness_s"]
    # Midpoint knots imply a quadratic Hermite interpolant.
    dv = np.diff(v)/h
    integral = np.zeros(v.shape[1]-1)
    nodes, weights = leggauss(3)
    for node, weight in zip((nodes+1)/2, weights/2):
        vel = v[:, :-1]+node*h*dv
        disp = u[:, :-1]+node*h*(v[:, :-1]+vel)/2
        body = -field(p, dv+alpha*vel)
        body[:, 0, 0, 0] -= acc[:, :-1]+node*np.diff(acc)
        integral += weight*h*work(p, 1200*body, disp+beta*vel)
    if not np.all(np.isfinite(integral) & (integral >= 0)):
        raise ArithmeticError("invalid residual work")
    envelope = np.sqrt(compliance*np.cumsum(integral)/(2*beta))
    probe = data["relative_probes"]["side"]
    means = exposures(h, probe["readout"]["tau_s"], probe["windows_s"],
                      read @ u[:, :-1], read @ v[:, :-1], read @ dv)
    return dict(trial_exposures_m=means.tolist(), p=p, steps_per_ms=steps, tiles=tiles, count=count,
                compliance_m_N=compliance, peak_trial_knot_m=float(abs(read @ u).max()),
                integrated_defect_J_s=float(integral.sum()),
                end_ms=[9, 30, 100], estimated_envelope_m=envelope[
                    np.array([9, 30, 100])*steps-1].tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key, default in (("p", 2), ("steps", 2), ("tiles", 2), ("count", 4)):
        parser.add_argument("--"+key, type=int, default=default)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
