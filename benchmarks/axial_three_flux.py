"""Three continuum rod kernels coupled only at the guided crosshead."""
import argparse
import json

import numpy as np
from scipy.special import erfcx

from .axial_three import branches
from .shoe_axial_flux import kernels, detached


def unit(times, short_s=.8):
    """Use half-line Robin heating before the tip return, then a finite series."""
    mean, face = detached(times)
    z = 400*np.sqrt(1e-5*times)
    flux = erfcx(z)
    return (np.where(times < short_s, (flux-1+2*z/np.sqrt(np.pi))/8, (mean-300)/20),
            np.where(times < short_s, 1-flux, (face-300)/20))


def study(hz=64, images=3):
    if type(hz) is not int or hz < 1:
        raise ValueError("positive integer steps per second required")
    signs, tangents, poses = branches()
    dt = 1/hz
    t = np.arange(7*hz+1)/hz
    m, f = kernels(t, images)
    old = (np.diff(f)-t[:-1]*np.diff(m))/dt
    new = np.diff(m)-old
    # Subtract a known constant-h solution including the bath step.
    base = np.array([20., 15., 12.])
    jump = np.array([-30., 0., 8.])
    start = unit(t)
    change = unit(np.maximum(t-6, 0.))
    mean, face = [300+v[:, None]*base+w[:, None]*jump for v, w in zip(start, change)]
    left, right = np.zeros((2, 7*hz, 3))
    force, surface_delta, mean_delta = np.zeros((3, 3))
    scale = dt/40000
    snapshots = []
    maximum = 0.
    for i in range(7*hz):
        bath = 300+base+(jump if i >= 6*hz else 0.)
        h = 4000+100*force
        left[i] = h*(bath*np.exp(-2e-7*force)-face[i]-surface_delta)-4000*(bath-face[i])
        history = left[i::-1].T@old[:i+1]+right[:i][::-1].T@new[1:i+1]
        for iteration in range(40):
            h = 4000+100*force
            factor = np.exp(2e-7*force)
            right[i] = (h*(bath/factor-face[i+1]-history)-4000*(bath-face[i+1]))/(1+h*new[0])
            trial = mean_delta+scale*(left[i]+right[i])
            free = 400*((mean[i+1]+trial)*factor-300)-2000
            choice = (signs@free).min(axis=1).argmax()
            update = tangents[choice]@free
            if np.max(abs(update-force)) < 1e-9:
                break
            force = update
        else:
            raise ArithmeticError("endpoint force iteration failed")
        maximum = max(maximum, iteration+1)
        force = update
        surface_delta = history+new[0]*right[i]
        mean_delta = trial
        if i+1 in (5*hz, 6*hz, 7*hz):
            pose = poses[choice]@free
            snapshots.append(dict(time_s=t[i+1], compression_N=force.tolist(),
                                  right_free_nm=free[2], right_overlap_nm=free[2]-pose.sum()))
    return dict(hz=hz, images=images, snapshots=snapshots, max_iterations=maximum,
                max_right_flux_correction_W_m2=float(np.max(np.abs([left[:, 2], right[:, 2]]))))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--hz", type=int, default=64)
    p.add_argument("--images", type=int, default=3)
    print(json.dumps(study(**vars(p.parse_args())), allow_nan=False))
