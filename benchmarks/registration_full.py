"""Synthetic full-coordinate Q2 pulse integration and three-level axis changes."""
import argparse
import json

import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.sparse.linalg import splu

from .patch_registration import hex_system, patches, setup
from .pulse_audit import RATE, project
from .registration_design import readings
from .registration_holdout import TEST_MS

# Fourth-order singly diagonally implicit Runge-Kutta. Last stage is the update.
A = np.array([[1/4, 0, 0, 0, 0],
              [1/2, 1/4, 0, 0, 0],
              [17/50, -1/25, 1/4, 0, 0],
              [371/1360, -137/2720, 15/544, 1/4, 0],
              [25/24, -49/48, 125/16, -85/12, 1/4]])


def direct(mass, stiff, damp, load, taps, windows, shifts_ms, steps):
    """All free DOFs in SI units, two separate drives, gates in periods."""
    gates = windows+np.array(shifts_ms)[:, None, None]*.001*RATE
    return integrate(mass, stiff, damp, load, taps, gates, steps, RATE)


def integrate(mass, stiff, damp, load, taps, gates, steps, rate):
    """Gate pairs in cycles and one finite sine of frequency rate in Hz."""
    if not 0 < rate < np.inf:
        raise ValueError("use a positive finite frequency")
    if type(steps) is not int or steps < 8 or steps % 8:
        raise ValueError("use positive multiples of eight steps per period")
    if np.min(gates) < 0 or np.any(np.diff(gates, axis=2) <= 0):
        raise ValueError("use positive windows after the start")
    h = 1/(rate*steps)
    d = h/4
    lu = splu((mass+d*d*stiff+d*damp).tocsc())
    t = np.arange(int(np.ceil(gates.max()*steps))+1)/steps
    tau = t[:-1, None]+A.sum(axis=1)/steps
    phase = np.clip(tau[:, :, None]-[0., .125], 0., 1.)
    base = (phase-np.sin(2*np.pi*phase)/(2*np.pi))*[1., .5]/(2*np.pi*rate**2)
    q, v = np.zeros((2, *load.shape))
    # Optional leading array of footprint pairs shares the same trajectory.
    u, speed = np.zeros((2, len(t), len(taps) if taps.ndim == 3 else 1, 2, 2))
    for i, displacements in enumerate(base, 1):
        stages = []
        for row, excitation in zip(A, displacements):
            p, w = q.copy(), v.copy()
            for coef, (velocity, acceleration) in zip(row, stages):
                p += h*coef*velocity
                w += h*coef*acceleration
            # Stage displacement p+d*(w+d*a), stage velocity w+d*a.
            a = lu.solve(load*excitation-stiff @ (p+d*w)-damp @ w)
            stages.append((w+d*a, a))
        v = stages[-1][0]
        q = p+d*v
        u[i], speed[i] = taps @ q, taps @ v
    primitive = CubicHermiteSpline(t, u, speed/rate).antiderivative()
    area = np.diff(primitive(gates), axis=2)[:, :, 0]
    # Pair each clock with its own detector for every sampling scheme.
    near = area[:, 0, ..., 0, :]/np.diff(gates[:, 0])[:, None, :]
    far = area[:, 1, ..., 1, :]/np.diff(gates[:, 1])[:, None, :]
    result = (near-far)*1.e9/.075
    return result.transpose(1, 0, 2).reshape(len(taps), -1) if taps.ndim == 3 else result.ravel()


def operators(model, xyz):
    x, y, z = xyz
    points = patches(model, [[26.3, 25.6, -5.8, 1.45]])[0]
    k, m, bed, load, probe = hex_system(x, points, yz=(y, z))
    weights = np.asarray(model["exposure"]["footprints"])[:, :18]
    return m, k+bed, model["stiffness_s"]*k, load, weights @ probe[2*len(points):]


def audit(n=2, modes=24, steps=(64, 128, 256), axes=False):
    if n < 1 or modes < 1:
        raise ValueError("use a positive mesh size and mode count")
    model, _ = setup(32, 128)
    exposure = model["exposure"]
    windows = np.array(exposure["windows_s"]).reshape(2, 2)*RATE
    windows[1] += exposure["far_offset_s"]*RATE

    def reduced(ops):
        return readings(project(*ops, modes), windows, TEST_MS)

    ops = operators(model, [n]*3)
    ref = reduced(ops)
    result = dict(modes=modes, shifts_ms=TEST_MS, pulse_order=["translation", "twist"],
                  cells=[4*n, n, n], dofs=ops[0].shape[0], projected_nrad=ref.tolist())
    if axes:
        result["increments_nrad"] = {}
        for i, axis in enumerate("xyz"):
            values = [ref]
            for level in (1, 2):
                counts = [n]*3
                counts[i] += level
                values.append(reduced(operators(model, counts)))
            result["increments_nrad"][axis] = np.diff(values, axis=0).tolist()
    else:
        result["full_minus_projected_nrad"] = {
            str(count): (direct(*ops, windows, TEST_MS, count)-ref).tolist() for count in steps}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=2)
    parser.add_argument("--modes", type=int, default=24)
    parser.add_argument("--steps", type=int, nargs="+", default=[64, 128, 256])
    parser.add_argument("--axes", action="store_true")
    print(json.dumps(audit(**vars(parser.parse_args())), allow_nan=False))
