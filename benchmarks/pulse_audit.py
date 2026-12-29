"""Separate drive, shutter, time integration and modal errors on a graded P2 mount."""
import argparse
import json
from functools import lru_cache

import numpy as np
from scipy.linalg import expm
from scipy.sparse.linalg import splu

from os_physics import solve
from os_physics.support_drive import _bed, _modes, _inertia_system, quadratic_nodes
if __package__:
    from .graded_modes import case
else:
    from graded_modes import case

RATE = 1024.
START = np.array([0., .125])


def excitation(t):
    x = np.asarray(t)[:, None]-START
    return np.where((x > 0) & (x < 1), np.sin(2*np.pi*x)*[1., .5], 0.)


def drive(samples, steps):
    if type(samples) is not int or samples < 2 or type(steps) is not int or steps < samples or steps % samples:
        raise ValueError("use positive integer multiples of at least two input intervals")
    grid = np.linspace(0., 2., samples+1)
    t = np.linspace(0., 2., steps+1)
    return t, np.column_stack([np.interp(t, grid, a) for a in excitation(grid).T])


def setup(samples, steps, grade=.9, far_offset_s=90.e-6):
    if not -1 <= grade <= 1 or not -.001 <= far_offset_s <= 2/RATE-.0012:
        raise ValueError("use grade in [-1,1] and keep far exposure inside the history")
    model = case(grade)
    del model["audit_modes"]
    patterns = np.array([row["pattern"] for row in model.pop("cross_spectrum")["inputs"]])
    t, a = drive(samples, steps)
    model["transient"] = dict(times_s=(t/RATE).tolist(), support_m_s2=(a @ patterns).tolist())
    model["exposure"].update(windows_s=[[.001, .0012]*2], far_offset_s=far_offset_s)
    return model, patterns


def system(model, patterns, modes, tap_groups=None):
    """Dimensionless time tau=1024t and coordinates 1024²u, including support motion."""
    structure = model["structure"]
    _, k, m, _, edges = _inertia_system(**dict(structure, fixed=[]), order=2)
    xyz = quadratic_nodes(structure["nodes_m"], structure["tetrahedra"])
    fixed = np.array(structure["fixed"])
    bed = _bed(dict(structure, nodes_m=xyz), fixed, np.zeros(k.shape[0]), model["face_springs"], edges)
    rigid = bed.diagonal()[fixed] == 0
    if np.any(patterns[:, rigid]):
        raise ValueError("only spring anchors may move in this audit")
    free = np.setdiff1d(np.arange(k.shape[0]), fixed[rigid])
    block = np.ix_(free, free)
    load = bed[np.ix_(free, fixed)] @ patterns.T
    mass, stiff, damp = m[block], (k+bed)[block], model["stiffness_s"]*k[block]
    weights = np.array(model["exposure"]["footprints"])
    ids = np.array(model["observe"])
    if tap_groups is not None:
        taps = np.zeros((*tap_groups.shape[:2], k.shape[0]))
        taps[:, :, 2::3] = tap_groups
        return project(mass, stiff, damp, load, taps[:, :, free], modes)
    taps = np.zeros((2, k.shape[0]))
    taps[:, 3*ids+2] = weights
    near, far = weights @ xyz[ids, 0]
    return project(mass, stiff, damp, load, taps[:, free], modes), far-near


def project(mass, stiff, damp, load, taps, modes):
    _, phi = _modes(stiff, mass, modes)
    # Include the two static responses so low frequency anchor motion is
    # represented even when few vibration modes are retained.
    static = splu(stiff.tocsc()).solve(load)
    basis = np.linalg.qr(np.column_stack((phi, static)))[0]
    n = basis.shape[1]
    inv = np.linalg.solve(basis.T @ (mass @ basis), basis.T)
    mat = np.zeros((2*n+6, 2*n+6))
    mat[:n, n:2*n] = np.eye(n)
    mat[n:2*n, :n] = -inv @ (stiff @ basis)/RATE**2
    mat[n:2*n, n:2*n] = -inv @ (damp @ basis)/RATE
    mat[n:2*n, -6:-4] = inv @ load/RATE**2
    mat[-6:-4, -4:-2] = np.eye(2)
    if taps.ndim == 3:
        group = np.repeat(mat[None, :, :], len(taps), axis=0)
        group[:, -2:, :n] = taps @ basis
        return group
    mat[-2:, :n] = taps @ basis
    return mat


def continuous(mat, times, samples=None, amplitudes=(1., 1.)):
    """Exact reduced linear dynamics under finite sines or acceleration ramps."""
    knots = np.linspace(0., 2., samples+1) if samples is not None else np.r_[START, START+1, 2.]
    grid = np.union1d(knots, times)
    if samples is not None:
        drive_values = amplitudes*np.column_stack([np.interp(grid, knots, a) for a in excitation(knots).T])
    augmented = np.zeros((len(mat)+4, len(mat)+4))
    augmented[:-4, :-4] = mat
    augmented[-8:-6, -4:-2] = np.eye(2)
    augmented[-4:-2, -2:] = np.eye(2)
    if samples is None:
        augmented[-2:, -4:-2] = -(2*np.pi)**2*np.eye(2)

    @lru_cache(maxsize=32)
    def advance(step):
        return expm(augmented*step)[:-4]

    state = np.zeros((len(grid), len(mat)))
    for i, (a, b) in enumerate(zip(grid, grid[1:])):
        if samples is not None:
            acc = drive_values[i]
            slope = (drive_values[i+1]-acc)/(b-a)
        else:
            phase = a-START
            active = (phase >= 0) & (phase < 1)
            acc = np.sin(2*np.pi*phase)*active*[1., .5]*amplitudes
            slope = 2*np.pi*np.cos(2*np.pi*phase)*active*[1., .5]*amplitudes
        state[i+1] = advance(b-a) @ np.r_[state[i], acc, slope]
    return state[np.searchsorted(grid, times)]


def trapezoid(mat, t, acc):
    """First-order trapezoid is equivalent to average-acceleration Newmark."""
    h = t[1]-t[0]
    identity = np.eye(len(mat))
    propagator = np.linalg.solve(identity-.5*h*mat,
                                 np.column_stack((identity+.5*h*mat, .5*h*identity[:, -4:-2])))
    state = np.zeros((len(t), len(mat)))
    for i, pair in enumerate(acc[1:]+acc[:-1]):
        state[i+1] = propagator @ np.r_[state[i], pair]
    return state


def time_errors(mat, dx, exposure, samples, steps, full):
    t, acc = drive(samples, steps)
    windows = np.reshape(exposure["windows_s"], (2, 2))*RATE
    windows[1] += exposure["far_offset_s"]*RATE
    times = np.union1d(t, windows)

    def angle(values):
        return float(np.arctan2(values[0]-values[1], dx*RATE**2))

    def integrated(states):
        return np.array([(states[np.searchsorted(times, b), j-2]-states[np.searchsorted(times, a), j-2])/(b-a)
                      for j, (a, b) in enumerate(windows)])

    def sampled(states):
        values = states @ mat[-2:].T
        means = []
        for j, (a, b) in enumerate(windows):
            knots = np.r_[a, t[(t > a) & (t < b)], b]
            y = np.interp(knots, t, values[:, j])
            means.append(.5*np.diff(knots) @ (y[:-1]+y[1:])/(b-a))
        return angle(means)

    means = integrated(continuous(mat, times))
    reference = angle(means)
    ramps = continuous(mat, times, samples)
    exact = angle(integrated(ramps))
    exposed = sampled(ramps[np.searchsorted(times, t)])
    reduced = sampled(trapezoid(mat, t, acc))
    return dict(sine_means_m=(means/RATE**2).tolist(),
                sine_reference_rad=reference, reading_rad=full, input_error_rad=exact-reference,
                exposure_error_rad=exposed-exact, integration_error_rad=reduced-exposed,
                reduction_difference_rad=full-reduced)


def audit(samples, steps, modes, grade=.9, far_offset_s=90.e-6):
    model, patterns = setup(samples, steps, grade, far_offset_s)
    mat, dx = system(model, patterns, modes)
    full = solve(model)["history"]["exposures"][0]["reading_rad"]
    return dict(input_intervals=samples, integration_steps=steps, modes=modes,
                grade=grade, far_offset_s=far_offset_s,
                **time_errors(mat, dx, model["exposure"], samples, steps, full))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    parser.add_argument("--samples", type=int, default=32)
    parser.add_argument("--steps", type=int, default=128)
    parser.add_argument("--modes", type=int, default=24)
    parser.add_argument("--grade", type=float, default=.9)
    parser.add_argument("--far-offset-us", type=float, default=90.)
    args = parser.parse_args()
    config = dict(grade=args.grade, far_offset_s=args.far_offset_us*1.e-6)
    if args.emit:
        print(json.dumps(setup(args.samples, args.steps, **config)[0]))
    else:
        print(json.dumps(audit(args.samples, args.steps, args.modes, **config)))
