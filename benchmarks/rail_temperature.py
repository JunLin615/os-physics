"""Synthetic translating rod. Check the cosine solution by reflected Gaussians."""
import json
from pathlib import Path
import argparse

import numpy as np
from scipy.integrate import quad_vec
from scipy.special import erf

from os_physics import solve


def case(modes=512, width=0.):
    data = json.loads((Path(__file__).parents[1]/"examples/rail.json").read_text())
    data["rail"]["thermal"] = dict(initial_K=300., area_m2=1e-5,
                                   capacity_J_m3K=1e6, conductivity_W_mK=10.,
                                   modes=modes, source_width_m=width)
    return data


def images(t, samples, width=0.):
    # y = 0 and 10 mm edges each carry 1.5 N shear once sliding.
    # Short reversal unloads 4 um, leaving 2 um before yield.
    left, length, alpha = -.013, .024, 1e-5
    x = np.asarray(samples)[:, None]-left
    offsets = 2*length*np.arange(-6, 7)

    def stroke(s, t0, travel, speed):
        y = np.array([0., .01])-left-travel-speed*(t-t0-s*s)
        distance = np.r_[y[:, None]+offsets, -y[:, None]+offsets].ravel()
        # s = sqrt(time lag) cancels the kernel singularity.
        if width:
            scale = 2*np.sqrt(alpha)*s
            dx = x-distance
            mass = erf((dx+width/2)/scale)-erf((dx-width/2)/scale)
            return mass.sum(axis=1)*s*1.5*abs(speed)*.75/(10*width)
        kernel = np.exp(-(x-distance)**2/(4*alpha*s*s)).sum(axis=1)
        return kernel*1.5*abs(speed)*.75/(10*np.sqrt(np.pi*alpha))

    rise = 0.
    for begin, travel, speed in [(0., 0., .012), (2., .011996, -.011996)]:
        if t >= begin+1:
            onset = begin+(3e-6 if begin == 0 else 2e-6)/abs(speed)
            rise += quad_vec(stroke, np.sqrt(t-begin-1), np.sqrt(t-onset),
                             args=(begin, travel, speed), epsabs=1e-12)[0]
    return 300+rise


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--width", type=float, default=0., help="uniform source width in m")
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(width=args.width)))
    else:
        x = case()["rail"]["nodes_m"]
        reference = np.array([images(t, x, args.width) for t in (1, 2, 3)])
        print("image peak rise K", (reference-300).max(axis=1))
        print("modes | maximum absolute node error mK at 1, 2, 3 s")
        for modes in (16, 64, 256, 512):
            rows = solve(case(modes, args.width))["history"]
            values = [row["rail"]["temperature_K"] for row in rows]
            print(modes, np.max(abs(values-reference), axis=1)*1e3)
