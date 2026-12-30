"""Three continuum rod kernels coupled only at the guided crosshead."""
import argparse
import json

import numpy as np
from scipy.special import erfcx
from scipy.optimize import brentq

from .axial_three import branches
from .shoe_axial_flux import kernels, detached


def unit(times, short_s=.8, bi=8):
    """Use half-line Robin heating before the tip return, then a finite series."""
    mean, face = detached(times, bi)
    z = (bi/.02)*np.sqrt(1e-5*times)
    flux = erfcx(z)
    return (np.where(times < short_s, (flux-1+2*z/np.sqrt(np.pi))/bi, (mean-300)/20),
            np.where(times < short_s, 1-flux, (face-300)/20))


def switch_response(t, match):
    # Fixed reference conductance near the loaded left value at 6 seconds.
    # The actual conductance remains force-dependent on all rods.
    delta = np.array([4524., 0., 0.]) if match else np.zeros(3)
    age = np.maximum(t-6, 0.)
    profiles = [unit(age, bi=8+d*.002) for d in delta]
    return delta, [np.column_stack(v) for v in zip(*profiles)]


def _onset(t, dt, delta, left, right):
    # Continue the centre-only load through a candidate right touch.
    # At zero right force, the support shift equals the right free
    # expansion. This fixes the required centre force without a tangent.
    def residual(u):
        time = t+dt*u
        start = float(unit(np.asarray(time))[0])
        switch = float(unit(np.asarray(time-6))[0])
        right_nm = 400*(12*start+8*switch)-2000
        force = .4*right_nm
        correction = delta+dt/40000*u*(2*left+u*(right-left))
        centre = (300+15*start+correction)*np.exp(2e-7*force)
        return right_nm+force*(1/5e12+.02/70e9)*1e13-400*(centre-305)

    if residual(0) <= 0 <= residual(1):
        return t+dt*brentq(residual, 0., 1.)
    return None


def study(hz=64, images=3, onset=False, *, post=False, gap_nm=0., bath_K=0., capture=None, match=False):
    if type(hz) is not int or hz < 1:
        raise ValueError("positive integer steps per second required")
    gap_nm = np.asarray(gap_nm, float)
    if gap_nm.shape not in ((), (3,)) or not np.isfinite(gap_nm).all():
        raise ValueError("one common gap change or three rod changes required")
    if (onset and post) or (not post and (np.any(gap_nm) or bath_K)):
        raise ValueError("use post alone for changed inputs")
    if not (np.max(abs(gap_nm)) <= 100 and abs(bath_K) <= 1):
        raise ValueError("compare small changes around the original inputs")
    signs, tangents, poses = branches()
    dt = 1/hz
    count = 10*hz if post else 7*hz+((hz+19)//20 if onset else 0)
    t = np.arange(count+1)/hz
    m, f = kernels(t, images)
    old = (np.diff(f)-t[:-1]*np.diff(m))/dt
    new = np.diff(m)-old
    # Subtract a known constant-h solution including the bath step.
    base = np.array([20., 15., 12.])+bath_K
    jump = np.array([-30., 0., 8.])
    start = unit(t)
    extra, change = switch_response(t, match)
    mean, face = [300+v[:, None]*base+w*jump for v, w in zip(start, change)]
    left, right = np.zeros((2, count, 3))
    force, surface_delta, mean_delta = np.zeros((3, 3))
    scale = dt/40000
    snapshots = []
    maximum = 0.
    touch = None
    crossings = []
    last = -2000-np.broadcast_to(gap_nm, (3,))[2]
    if capture is not None:
        capture.append(force.copy())
    for i in range(count):
        bath = 300+base+(jump if i >= 6*hz else 0.)
        h = 4000+100*force
        # One-sided jump flux differs from the initial Robin coefficient.
        offset = extra*jump*(1-change[1][i:i+2]) if i >= 6*hz else (0., 0.)
        left[i] = h*(bath*np.exp(-2e-7*force)-face[i]-surface_delta)-4000*(bath-face[i])-offset[0]
        history = left[i::-1].T@old[:i+1]+right[:i][::-1].T@new[1:i+1]
        for iteration in range(40):
            h = 4000+100*force
            factor = np.exp(2e-7*force)
            right[i] = (h*(bath/factor-face[i+1]-history)-4000*(bath-face[i+1])-offset[1])/(1+h*new[0])
            trial = mean_delta+scale*(left[i]+right[i])
            free = 400*((mean[i+1]+trial)*factor-300)-2000-gap_nm
            choice = (signs@free).min(axis=1).argmax()
            update = tangents[choice]@free
            if onset and i >= 7*hz:
                update = np.array([0., free[1]/(2.5+(1/5e12+.02/70e9)*1e13), 0.])
            if np.max(abs(update-force)) < 1e-9:
                break
            force = update
        else:
            raise ArithmeticError("endpoint force iteration failed")
        maximum = max(maximum, iteration+1)
        force = update
        surface_delta = history+new[0]*right[i]
        if capture is not None:
            capture.append((left[i].copy(), right[i].copy(), force.copy()))
        if onset and i >= 7*hz:
            if force[1] <= 0 or free[0] >= 2.5*force[1] or np.any(right[:i+1,2]):
                raise ArithmeticError("centre-only continuation unavailable")
            touch = _onset(t[i], dt, mean_delta[1], left[i,1], right[i,1])
            if touch is not None:
                break
        mean_delta = trial
        pose = poses[choice]@free
        if post:
            overlap = free[2]-pose.sum()
            if (overlap > 0) != (last > 0):
                crossings.append(dict(enter=bool(overlap > 0), bracket_s=[t[i],t[i+1]]))
            last = overlap
        if i+1 in (5*hz, 6*hz, 7*hz, 8*hz, 9*hz, 10*hz):
            snapshots.append(dict(time_s=t[i+1], compression_N=force.tolist(),
                                  right_free_nm=free[2], right_overlap_nm=free[2]-pose.sum()))
    result = dict(hz=hz, images=images, snapshots=snapshots, max_iterations=maximum,
                max_right_flux_correction_W_m2=float(np.max(np.abs([left[:, 2], right[:, 2]]))))
    if post:
        result.update(gap_change_nm=gap_nm.tolist(), bath_change_K=bath_K, right_transitions=crossings)
    if onset:
        result["right_touch_s"] = touch
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--hz", type=int, default=64)
    p.add_argument("--onset", action="store_true")
    p.add_argument("--images", type=int, default=3)
    p.add_argument("--post", action="store_true")
    p.add_argument("--gap-nm", type=float, default=0.)
    p.add_argument("--bath-K", type=float, default=0.)
    print(json.dumps(study(**vars(p.parse_args())), allow_nan=False))
