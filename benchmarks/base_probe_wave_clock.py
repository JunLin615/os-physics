"""Continuous timing test of the seventh gate on the used sixth axial pulse."""
import argparse
import json
from math import isfinite

import numpy as np

from .base_probe_wave import LIMIT, TRAVEL
from .base_probe_wave_transfer import SIXTH


def modes(n):
    if type(n) is not int or n < 1:
        raise ValueError("positive line cell count required")
    j = np.arange(n)
    theta = np.pi*(j+.5)/n
    d = (2+np.cos(theta))/3
    return (2*n/TRAVEL)*np.sin(theta/2)/np.sqrt(d), -(-1.)**j/(n*d*np.tan(theta/2))


def integral(t, omega, coeff):
    """Line minus continuum area, after canceling the common sensor initialization."""
    tau = SIXTH.tau_s
    knots = np.array(SIXTH.times_ms)/1000
    jumps = np.diff(np.diff(SIXTH.acc_tenths)/10/np.diff(knots), prepend=0.)

    def base(h):
        s = np.maximum(0., h)
        return (s**4/24-tau*s**3/6+tau**2*s**2/2-tau**3*s-tau**4*np.expm1(-s/tau))

    total = np.zeros_like(t, dtype=float)
    for start, jump in zip(knots[:-1], jumps, strict=True):
        h = np.maximum(0., t-start)
        decay = np.exp(-h/tau)
        phase = np.outer(h, omega)
        cosine = (np.cos(phase)+omega*tau*np.sin(phase)-decay[:, None])/(1+(omega*tau)**2)
        ramp = h*h/2-tau*h+tau**2*(1-decay)
        line = (ramp[:, None]-((1-decay)[:, None]-cosine)/omega**2) @ (coeff/omega**2)
        difference = line+base(h)
        for i in range(4):  # 5, 15, 25, 35 ms through the end of the drive
            difference -= 2*(-1)**i*base(h-(2*i+1)*TRAVEL)
        total += jump*difference
    return total


def study(n=48, edge_us=50., cells=512, common=False):
    if not isfinite(edge_us) or not 0 <= edge_us < (9000 if common else 750):
        raise ValueError("shift must preserve the selected and adjacent gates")
    if type(cells) is not int or cells < 2 or cells % 2:
        raise ValueError("positive even grid count required")
    omega, coeff = modes(n)
    a, b = np.array(SIXTH.edges_ms[6:8])/1000
    offsets = np.linspace(-edge_us, edge_us, cells+1)*1e-6
    start, end = [integral(t+offsets, omega, coeff) for t in (a, b)]
    sizes = np.abs(SIXTH.acc_tenths)/10
    impulse = (sizes[1:]+sizes[:-1]) @ np.diff(SIXTH.times_ms)/2000
    speed = float(impulse*(np.sum(abs(coeff))+7))
    return dict(n=n, edge_us=edge_us, cells=cells, common=common,
                **margin(a, b, offsets, offsets, start, end, speed, common))


def margin(a, b, opening, closing, start, end, speed, common):
    # Each primitive has interpolation error <= speed*spacing²/8.
    radius = speed*sum(float(np.max(np.diff(grid)))**2 for grid in (opening, closing))/8
    rows = []
    for sign in (1, -1):
        left = sign*start-LIMIT*opening
        right = sign*end-LIMIT*closing
        if common:
            i = j = int(np.argmax(right-left))
        else:
            i, j = int(np.argmin(left)), int(np.argmax(right))
        duration = b-a+closing[j]-opening[i]
        delta = end[j]-start[i]
        margin = float(sign*delta-LIMIT*duration)
        rows.append(dict(sign=sign, opening_us=float(opening[i]*1e6), closing_us=float(closing[j]*1e6),
                         error_m=float(delta/duration), sampled_margin_m_s=margin,
                         upper_margin_m_s=margin+radius))
    maximum = max(row["sampled_margin_m_s"] for row in rows)
    status = "exceeded" if maximum > 0 else "within" if maximum+radius <= 0 else "unresolved"
    return dict(status=status,
                interpolation_m_s=radius, speed_m_s=speed, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=48)
    parser.add_argument("--edge-us", type=float, nargs="+", default=[0., 50.])
    parser.add_argument("--cells", type=int, default=512)
    parser.add_argument("--common", action="store_true")
    args = parser.parse_args()
    for edge in args.edge_us:
        print(json.dumps(study(args.n, edge, args.cells, args.common), allow_nan=False))
