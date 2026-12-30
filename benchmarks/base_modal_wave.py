"""Check modal band omission throughout a synthetic unit step."""
import json
from math import cos, exp, pi, sin

import numpy as np
from scipy.optimize import brentq

from os_physics.modal_reduction import scan_waveforms
from .base_probe_gap import upward


BANDS = {1: (1, 2), 2: (2,), (1, 2): (1,)}


def peak(frequencies, tau):
    # The raw derivative is sin(t), sin(2t)/2 or sin(t)*(1+cos(t)).
    # Between zeros the filtered derivative can cross zero at most
    # once (multiply its ODE by exp(t/tau)).
    def value(t):
        return sum((1-(cos(w*t)+w*tau*sin(w*t)+(w*tau)**2*exp(-t/tau))
                    /(1+(w*tau)**2))/w**2 for w in frequencies)

    def raw(t):
        return sum((1-cos(w*t))/w**2 for w in frequencies)

    cuts = [0, pi/2, pi, 3*pi/2, 6] if frequencies == (2,) else [0, pi, 6]
    if not tau:
        return max(map(raw, cuts))

    def difference(t):
        return raw(t)-value(t)

    roots = [brentq(difference, a, b) for a, b in zip(cuts, cuts[1:])
             if difference(a)*difference(b) < 0]
    return max(map(value, cuts+roots))


def study(tau, n):
    load = [[[0, 1, 1]]*2]
    read = [0, 1, 1]
    out, = scan_waveforms(np.eye(3), np.diag([.25, 1, 4]), [.25, 1, 4], np.eye(3),
                          BANDS, [0, 6], load, read, load, read, [0, 0, 0], tau,
                          subdivisions=n, mass_per_s=0, stiffness_s=0, bits=128)
    rows = []
    u = np.linspace(0, 1, 6001)
    t = (np.arange(n)[:, None]+u)*6/n
    for count, frequencies in BANDS.items():
        wave, = out[count]["waveforms"]
        y = np.zeros_like(t)
        for w in frequencies:
            cosine = np.cos(w*t)
            if tau:
                r = w*tau
                cosine = (cosine+r*np.sin(w*t)+r*r*np.exp(-t/tau))/(1+r*r)
            y += (1-cosine)/w**2
        limits = np.asarray(wave["samples_m"], float)
        e = np.asarray(wave["interpolation_m"], float)[:, None]
        low, high = (v[:-1, None]*(1-u)+v[1:, None]*u for v in limits.T)
        missed = np.count_nonzero((y < low-e) | (y > high+e))
        lo, hi = wave["peak_abs_m"]
        target = peak(frequencies, tau)
        rows.append(dict(count=count, peak_abs_m=[-upward(-lo), upward(hi)],
                         analytic_peak_m=target, peak_inside=lo <= target <= hi,
                         missed=int(missed), checks=y.size))
    return dict(tau_s=tau, pieces=n, rows=rows)


if __name__ == "__main__":
    for tau in (None, .5):
        for n in (6, 48):
            print(json.dumps(study(tau, n), allow_nan=False))
