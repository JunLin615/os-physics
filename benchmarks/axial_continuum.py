"""Enclose continuous rod trial temperatures between boundary-flux saves."""
import argparse
import json

import numpy as np
from scipy.signal import fftconvolve

from .axial_three_flux import study, unit, switch_response
from .shoe_axial_flux import kernels


def convolution(x, weights):
    return fftconvolve(x, weights[:, None], axes=0)[:len(x)]


def surface(left, right, dt):
    """Exact image integral at knots and a chord error on each open span.

    Level jumps multiply the concave step response. Slope jumps multiply
    its convex primitive. Twice the midpoint gap bounds each chord error.
    """
    t = np.arange(2*len(left)+1)*(dt/2)
    step, first = kernels(t, 3)
    ramp = step*t-first
    inc = np.diff(step[::2])
    past = (np.diff(first[::2])-t[::2][:-1]*inc)/dt
    values = convolution(left, past)+convolution(right, inc-past)
    jumps = left.copy()
    jumps[1:] -= right[:-1]
    slopes = (right-left)/dt
    slopes[1:] -= slopes[:-1]
    bound = sum(convolution(abs(x), abs(np.diff(k, n=2)[::2]))
                for x, k in ((jumps, step), (slopes, ramp)))
    # Absolute tail of the step response at all ages <= 10 s, n >= 4.
    # 40 n²/t >= 64 + 36 (n-4). Allow for endpoint and midpoint tails.
    if t[-1] > 10:
        raise ValueError("image bound requires at most ten seconds")
    tail = 4*np.sqrt(10/(np.pi*1e7))*np.exp(-64)/(1-np.exp(-36))
    bound += tail*(np.maximum(abs(left), abs(right)).max(axis=0)
                   +4*(abs(jumps)+10*abs(slopes)).sum(axis=0))
    return np.vstack((np.zeros(3), values)), bound


def trial(hz, bath_K, match=False, gap_nm=0.):
    rows = []
    study(hz, post=True, bath_K=bath_K, capture=rows, match=match, gap_nm=gap_nm)
    left, right, forces = np.array(rows[1:]).transpose(1, 0, 2)
    force = np.vstack((rows[0], forces))
    dt = 1/hz
    tip, tip_error = surface(left, right, dt)
    return rebuild(hz, bath_K, gap_nm, match, force, left, right, tip, tip_error)


def rebuild(hz, bath_K, gap_nm, match, force, left, right, tip, tip_error):
    """Use the same trial force and correction flux for a changed detached bath."""
    dt = 1/hz
    mean = np.vstack((np.zeros(3), np.cumsum((left+right)*dt/40000, axis=0)))
    mean_error = abs(right-left)*dt/160000
    base = np.array([20., 15., 12.])+bath_K
    jump = np.array([-30., 0., 8.])
    t = np.arange(20*hz+1)/(2*hz)
    initial = unit(t)
    extra, change = switch_response(t, match)
    # Each positive Robin step response has decreasing derivative.
    # The bath switch is a knot. Charge the two responses separately.
    def chord(v):
        return abs(np.diff(v, n=2, axis=0)[::2])+5e-12

    mean_error = mean_error+chord(initial[0])[:, None]*base+chord(change[0])*abs(jump)
    start_error = chord(initial[1])[:, None]*base
    jump_error = chord(change[1])*abs(jump)
    face_error = start_error+jump_error
    background, face = [u[::2, None]*base+v[::2]*jump for u, v in zip(initial, change)]
    switched = (t[::2][:-1, None] >= 6)*jump
    bath = 300+base+switched
    return dict(gap_nm=gap_nm, force=force, left=left, right=right, bath=bath,
                extra=extra, switched=switched, jump_face=change[1][::2]*jump,
                start_error=start_error, jump_error=jump_error, mean=mean+background, mean_error=mean_error,
                face=face, face_error=face_error, tip=tip, tip_error=tip_error)


def report(hz, bath_K):
    r = trial(hz, bath_K)
    return dict(hz=hz, bath_K=bath_K, mean_rise_K=r["mean"][7*hz].tolist(),
                face_rise_K=(r["face"]+r["tip"])[7*hz].tolist(),
                max_mean_chord_K=r["mean_error"].max(axis=0).tolist(),
                max_face_chord_K=(r["tip_error"]+r["face_error"]).max(axis=0).tolist())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--hz", type=int, default=64)
    p.add_argument("--bath-K", type=float, default=.01)
    print(json.dumps(report(**vars(p.parse_args())), allow_nan=False))
