"""Continuous-time bounds on the translating strip, without modal truncation."""
import argparse
import json

import numpy as np
from scipy.special import erf, erfc

from .shoe_partner_square import CAP, L, YIELD

H = 1e4
D = 1e-5
T = .001


def gain(t):
    """Both bodies' remaining surface gains, including the exchange coefficient."""
    return H*(2*np.sqrt(t/(np.pi*1e7))+t/1e3)


def retained(distance, speed, lag_lo, lag_hi, end_lo, end_hi):
    """Lower and upper fractions of a free impulse within the later overlap.

    Arrays index source time and square-root lag. Fold a free Gaussian
    into [0,L]. On the shoe keep the unfolded interval [u, 2L-u].
    To bound from above discard the interval [0,u]. On the sheet
    keep [-(L-u), L-u]. The strip starts at least YIELD from its edge.
    """
    sigma = 2*np.sqrt(D*lag_hi)
    offset = np.maximum(0., distance-speed*end_hi)
    # The shoe impulse lies at least speed*lag+YIELD from u and
    # no farther than speed*lag+2*YIELD. Its coordinate is <= distance.
    near = .5*erfc((speed*lag_lo+YIELD)/sigma)
    far = .5*erfc((2*(L-distance)+speed*end_lo)/sigma)
    low = np.maximum(0., 1-near-far)
    # For positive lag, discard P(X<u)-P(X<0). The edge retreats
    # to zero by the final time, so a zero lower bound on u is safe.
    upper = np.ones_like(lag_hi)
    positive = lag_lo > 0.
    upper[positive] -= .5*erfc(
        (speed*lag_hi[positive]+2*YIELD)/(2*np.sqrt(D*lag_lo[positive])))
    upper = np.minimum(1., upper+.5*erfc((offset+speed*lag_lo+YIELD)/sigma))
    max_offset = np.maximum(0., distance-speed*end_lo)
    # end_lo gives the largest possible u, hence the smallest sheet width.
    sheet = erf(np.maximum(0., L-max_offset-2*YIELD)/sigma)
    return low, upper, sheet


def continuous(distance=.002, share=.8723134332533325, panels=256):
    """Real-arithmetic enclosures, conditional on the prescribed motion and kernels."""
    if (type(panels) is not int or panels < 1 or not 2*YIELD < distance <= L
            or not 0. <= share <= 1.):
        raise ValueError("positive panels, stroke above twice yield and unit share required")
    speed = distance/T
    ramp = YIELD/speed
    # Integrate each source panel exactly, resolving the linear startup.
    source = np.r_[ramp, np.linspace(2*ramp, T, panels+1)]
    energy = CAP*L*YIELD*speed*np.diff(source)
    energy[0] *= .5
    lag = T*np.linspace(0., 1., panels+1)**2
    a, b = lag[:-1], lag[1:]
    shoe = H*2*np.diff(np.sqrt(lag/(np.pi*1e7)))
    sheet = H*np.diff(lag)/1e3
    # Every impulse inside today's overlap has at least this fraction
    # left after lag r on either surface. Fold once at the outer edge.
    keep = .5*(erf((L-distance)/(2*np.sqrt(D*b)))+erf(speed*np.sqrt(a/(4*D))))
    adjoint_low = np.r_[0., np.cumsum((shoe+sheet)*keep)]*(1-gain(T))
    bounds = np.zeros((2, 2))
    free = np.zeros((2, 2))
    for start, stop, work in zip(source[:-1], source[1:], energy):
        end_lo, end_hi = start+a, stop+b
        s, upper, p = retained(distance, speed, a, b, end_lo, end_hi)
        lo = np.array([s, p])*(end_hi <= T)
        hi = np.array([upper, np.ones_like(upper)])*(end_lo < T)
        # Future exchanges subtract from the retained fraction. The
        # adjoint fixed point maps [0,1] into [0,gain(time left)].
        correction = gain(np.maximum(0., T-end_lo))
        index = np.searchsorted(lag, np.maximum(0., T-end_hi), side="right")-1
        weight = np.array([share*shoe, (1-share)*sheet])*work
        free[:, 0] += (weight*lo).sum(axis=1)
        free[:, 1] += (weight*hi).sum(axis=1)
        bounds[:, 0] += (weight*lo*(1-correction)).sum(axis=1)
        bounds[:, 1] += (weight*hi*(1-adjoint_low[index])).sum(axis=1)
    net = bounds[0]-bounds[1, ::-1]
    return dict(distance_m=distance, share=share, panels=panels,
                contraction=float(gain(T)), work_J=float(energy.sum()),
                free_by_body_J=free.tolist(), coupled_by_body_J=bounds.tolist(),
                shoe_out_J=net.tolist(), excludes_zero=bool(net[0]>0 or net[1]<0))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panels", type=int, default=256)
    parser.add_argument("--distance", type=float, default=.002)
    parser.add_argument("--share", type=float, default=.8723134332533325)
    print(json.dumps(continuous(**vars(parser.parse_args())), allow_nan=False))
