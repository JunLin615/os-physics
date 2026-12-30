"""Phase-blind sampling of a synthetic steady harmonic on two recorded clocks."""
import argparse
from fractions import Fraction as F
import json
import math
from pathlib import Path

import numpy as np

from .fin_causal import C, L, M, RHO, records


def blind_phase(t, frequency):
    """Minimum sampled peak of a unit sinusoid with arbitrary phase, in half turns."""
    f = F(str(frequency))
    t = np.asarray(t, float)
    if (f <= 0 or t.ndim != 1 or not len(t) or not np.isfinite(t).all()
            or not np.array_equal(t, np.rint(t*100)/100)):
        raise ValueError("positive frequency and finite centisecond times required")
    phases = sorted({(2*f*int(x)/100) % 1 for x in np.rint(t*100)})
    # Remove the largest empty gap modulo pi. Center the remaining arc at zero.
    gap, start = max((b-a, b) for a, b in zip(phases, phases[1:]+[phases[0]+1]))
    width = 1-gap
    offset = (-start-width/2) % 1
    return dict(phase_pi=str(offset), arc_pi=str(width), sampled_peak=math.sin(math.pi*float(width)/2))


def response(frequency, distance_m, near_s, far_s):
    """Complex ratio of indicated far to near amplitudes, insulated tip."""
    length = L-.008
    if not (0 < distance_m < length and 0 < frequency < math.inf
            and 0 <= near_s < math.inf and 0 <= far_s < math.inf):
        raise ValueError("check downstream distance, frequency and lag constants")
    s = 2j*math.pi*frequency
    q = np.sqrt(M*M+s*(RHO*C/15.))
    direct = np.exp(-q*distance_m)
    reflected = (1+np.exp(-2*q*(length-distance_m)))/(1+np.exp(-2*q*length))
    return direct*reflected*(1+s*near_s)/(1+s*far_s)


def study(runs, frequencies, distance_m=.007, near_s=0., far_s=0., slew=1.):
    if not 0 <= slew < math.inf:
        raise ValueError("finite nonnegative indicated speed required")
    for frequency in frequencies:
        gain = response(frequency, distance_m, near_s, far_s)
        amplitude = slew/(2*math.pi*frequency)
        rows = []
        for t, _, _ in runs:
            row = blind_phase(t, frequency)
            rows.append(dict(row, near_sample_K=amplitude*row["sampled_peak"]))
        yield dict(frequency_Hz=frequency, near_peak_K=amplitude,
                   boundary_peak_K=amplitude*abs(1+2j*math.pi*frequency*near_s),
                   far_peak_K=amplitude*abs(gain), clocks=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("first", type=Path)
    p.add_argument("second", type=Path)
    p.add_argument("--frequencies", nargs="+", type=float, default=[.1, 1., 2.5, 5., 50.])
    p.add_argument("--distance-m", type=float, default=.007)
    p.add_argument("--near-s", type=float, default=0.)
    p.add_argument("--far-s", type=float, default=0.)
    p.add_argument("--slew", type=float, default=1.)
    args = vars(p.parse_args())
    runs = records(args.pop("first"), args.pop("second"))
    print(json.dumps(list(study(runs, **args)), allow_nan=False))
