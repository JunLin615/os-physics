"""Full-overlap adjoint and moving-edge residual for the synthetic return."""
import argparse
import json
import math

import numpy as np
from scipy.special import erfc, exp1

from .shoe_partner_continuous import D, H, T
from .shoe_partner_square import CAP, L, YIELD


S = H*2/np.sqrt(np.pi*1e7)
P = H/1e3


def primitive(t, order):
    """Integral of the order-term Neumann polynomial for full overlap."""
    # Convolving j half-integrals and k-j integrals of unity yields
    # t**(k-j/2)/Gamma(1+k-j/2) before the last integration.
    total = np.zeros_like(t)
    for k in range(order+1):
        for j in range(k+1):
            power = 1+k-.5*j
            total += ((-1)**k*math.comb(k, j)*(H/np.sqrt(1e7))**j
                      * P**(k-j)*t**power/math.gamma(1+power))
    return total


def average_tail(shift, sigma):
    """Gaussian tail averaged over strip offsets Y through 2Y."""
    def integral(x):
        return x*erfc(x/sigma)-sigma/np.sqrt(np.pi)*np.exp(-(x/sigma)**2)
    return .5*(integral(shift+2*YIELD)-integral(shift+YIELD))/YIELD


def lag_tail(a, b, shift, strips):
    """Lower/upper offset averages integrated in square-root lag."""
    c = (shift[:, None]+np.linspace(YIELD, 2*YIELD, strips+1))/np.sqrt(4*D)

    def integral(t):
        t = t[:, None]
        z = c/np.sqrt(np.where(t > 0., t, 1.))
        return np.where(t > 0., np.sqrt(t)*erfc(z)-c/np.sqrt(np.pi)*exp1(z*z), 0.)

    losses = .5*S*(integral(b)-integral(a))
    return losses[:, 1:].mean(axis=1), losses[:, :-1].mean(axis=1)


def estimate(distance=.002, share=.8723134332533325, bins=None, panels=16384, strips=64):
    """Bounds with continuous time (bins=None) or a fixed midpoint clock."""
    if (type(panels) is not int or panels < 1 or type(strips) is not int or strips < 1
            or (bins is not None and (type(bins) is not int or bins < 1))
            or not 2*YIELD < distance <= L or not 0. <= share <= 1.):
        raise ValueError("positive counts, stroke above twice yield and unit share required")
    v = distance/T
    ramp = YIELD/v
    span = T-2*ramp
    power = CAP*L*YIELD*v
    width = L-distance
    gamma = v/(4*D)
    if bins is None:
        cuts = span*np.linspace(0., 1., panels+1)**2
        a, b = cuts[:-1], cuts[1:]
        shift = v*a
    else:
        dt = span/bins
        shift = v*dt*np.arange(bins)
        b = dt*(np.arange(bins)+.5)
        a = np.r_[0., b[:-1]]
    s = S*(np.sqrt(b)-np.sqrt(a))
    p = P*(b-a)
    eta = (s+p).sum()
    # The scalar F is the adjoint on a fictitious complete overlap.
    # For each lag integrate F over all source times with that lag.
    if bins is None:
        order = 12
        error = eta**(order+1)/(1-eta)
        lower = primitive(span-b, order)-span*error
        upper = primitive(span-a, order)+span*error
        lower = np.maximum(lower, 0.)
        loss_low = s*average_tail(v*b, np.sqrt(4*D*np.where(a > 0., a, 1.)))
        loss_low[0] = 0.
        loss_high = s*average_tail(v*a, np.sqrt(4*D*b))
    else:
        f = np.empty(bins)
        for i in range(bins):
            f[i] = (1-(s[1:i+1]+p[1:i+1]) @ f[:i][::-1])/(1+s[0]+p[0])
        lower = upper = dt*np.cumsum(f)[::-1]
        loss_low, loss_high = lag_tail(a, b, shift, strips)
    sigma = np.sqrt(4*D*b)
    # Reflection at y=0 restores at most the free mass below -u.
    # Integrate over remaining times (or dominate the convex midpoint sum).
    reflection = s*sigma/(4*v*np.sqrt(np.pi))*np.exp(-(shift/sigma)**2)
    far = .5*erfc(width/np.sqrt(4*D*span))
    sheet_loss = erfc(max(0., width-2*YIELD)/np.sqrt(4*D*span))
    shoe_lo = (s-loss_high) @ lower - s.sum()*span*far
    shoe_hi = (s-loss_low) @ upper + reflection.sum()
    sheet_lo = (1-sheet_loss)*(p @ lower)
    sheet_hi = p @ upper
    base = power*np.array([share*shoe_lo-(1-share)*sheet_hi,
                           share*shoe_hi-(1-share)*sheet_lo])

    # Missing shoe mass for a transfer at distance x from the edge is
    # <= ms*exp(-gamma*x) + far*sum(s). For a self bin use a Gaussian
    # tail majorant since geometric shift is zero despite positive lag.
    miss = .5*erfc(shift/sigma)
    if bins is not None:
        miss[0] = .5*np.exp(D*gamma**2*b[0])
    ms = s @ miss
    rest = p @ miss + eta*far
    # For the sheet the self-bin bound above may exceed 1/2, harmless.
    # Fold Y in [-L,3L] using the larger exponential for Y or 2L-Y,
    # bounded by their sum. Other images cost the free two-sided tail.
    moment = np.exp(np.minimum(0., -gamma*shift+D*gamma**2*b))
    weighted = s @ np.minimum(1., moment*(1+np.exp(-gamma*width))+erfc(L/sigma))
    # W-F = M F - K(W-F). The positive correction is <= MF + eta² m.
    m = min(eta, ms+rest)
    floor = rest+eta**2*m
    back = min(eta*m, ms*(weighted+p.sum())+eta*floor)
    shoe_error = min(s.sum()*m, ms*weighted+s.sum()*floor)
    sheet_error = m*p.sum()
    work = power*span
    correction = work*np.array([-share*s.sum()*back-(1-share)*sheet_error,
                                share*shoe_error+(1-share)*p.sum()*back])
    # Omit the ramp from this solve. It cannot change future weights.
    # Its own net contribution lies between minus/plus its component
    # gains. For the unequal startup clock bound the first row directly.
    if bins is None:
        ramp_s, ramp_p = S*np.sqrt(T), P*T
    else:
        t = (np.arange(bins)+.5)*dt
        ramp_s = S*(np.sqrt(ramp/2)+(dt/(np.sqrt(t+ramp)+np.sqrt(t))).sum())
        ramp_p = P*(ramp/2+span)
    if ramp_s+ramp_p >= 1.:
        raise ValueError("startup contraction unresolved")
    startup = power*ramp/2*np.array([-(1-share)*ramp_p, share*ramp_s])
    net = base+correction+startup
    return dict(bins=bins, full_weight_J=base.tolist(), edge_feedback_J=correction.tolist(),
                startup_J=startup.tolist(), shoe_out_J=net.tolist())


def compare(bins=512, **kwargs):
    exact = estimate(**kwargs)
    clock = estimate(bins=bins, **kwargs)
    delta = np.array(exact["shoe_out_J"])-clock["shoe_out_J"][::-1]
    return dict(inputs=dict(bins=bins, **kwargs), continuous=exact, midpoint=clock, continuous_minus_clock_J=delta.tolist(),
                excludes_zero=bool(delta[0]>0 or delta[1]<0))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bins", type=int, default=512)
    parser.add_argument("--panels", type=int, default=16384)
    parser.add_argument("--strips", type=int, default=64)
    parser.add_argument("--distance", type=float, default=.002)
    parser.add_argument("--share", type=float, default=.8723134332533325)
    print(json.dumps(compare(**vars(parser.parse_args())), allow_nan=False))
