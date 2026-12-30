"""Integrate a Lipschitz chord error against arbitrary unimodal kernel layers."""

import numpy as np


def edge(width, h, panels=32):
    """Upper bound on the prefix or suffix excess over h, in units of S/4."""
    t = np.arange(panels+1)/panels
    # Best apex for a prefix fraction t lies at t-t²/2. The second
    # derivative in t of 4(t-t²/2)² is at least -4 on [0,1].
    w = np.asarray(width)[..., None]
    values = 4*w*w*(t-.5*t*t)**2 - h*w*t
    return np.max(values, axis=-1) + .5*np.square(width/panels)


def excess(widths, h):
    """Largest excess area over a contiguous interval, normalised by S/4."""
    # Within a single tent the best subinterval of length x removes
    # similar triangles with total base w-x. Optimise over x in [0,w].
    single = max(0., max(widths)-h/2)**2
    if len(widths) == 1:
        return single
    # Otherwise there is one suffix and one prefix. Sum the intervening
    # whole widths by differences, scanning the left cut only once.
    distinct, inverse = np.unique(widths, return_inverse=True)
    tails = edge(distinct, h)[inverse]
    prefix = np.cumsum(widths*(widths-h))
    left = np.maximum.accumulate(tails[:-1]-prefix[:-1])
    return max(single, np.max(tails[1:]+prefix[:-1]+left))


def layers(widths, count=128):
    """Candidate thresholds are only used to minimise valid upper bounds."""
    w = np.asarray(widths, dtype=float)
    if (w.ndim != 1 or not len(w) or not np.all((w > 0) & np.isfinite(w))
            or type(count) is not int or count < 1):
        raise ValueError("positive finite widths and positive integer panel count required")
    h = np.unique(np.r_[np.linspace(0., 2*max(w), count+1), w @ w / sum(w)])
    return h, np.array([excess(w, value) for value in h])


def bound(profile, slew, gain, peaks):
    """Sum layer costs over densities with total mass and peak sum bounds."""
    if not all(0 <= x < np.inf for x in (slew, gain, peaks)):
        raise ValueError("check slew, absolute gain and sum of peaks")
    h, area = profile
    return float(slew*np.min(h*gain+area*peaks)/4)
