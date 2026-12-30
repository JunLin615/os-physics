"""Resolve depth on both translating surfaces with back-face images."""
import argparse
import json

import numpy as np
from scipy.special import erfc

from .shoe_partner_continuous import D, T
from .shoe_partner_kernel import S, average_tail
from .shoe_partner_square import CAP, L, YIELD


def images(edges, depth, back, terms=24):
    """Enclose each slab's h-weighted impulse mass on lag intervals."""
    if (not 0. < depth < np.inf or back not in ("insulated", "fixed")
            or type(terms) is not int or terms < 1):
        raise ValueError("finite positive depth, known back and positive image count required")
    edges = np.asarray(edges, dtype=float)
    if (edges.ndim != 1 or edges.size < 2 or edges[0] != 0.
            or not np.all(np.isfinite(edges)) or not np.all(np.diff(edges)>0.)):
        raise ValueError("increasing finite lag edges from zero required")
    q = np.zeros_like(edges)
    with np.errstate(over="ignore"):
        q[1:] = np.exp(-np.square(depth/np.sqrt(D*edges[1:])))
    if q[-1] >= 1.:
        raise ValueError("image ratio unresolved")
    lo = np.ones(len(q)-1)
    hi = lo.copy()
    for i in range(1, terms+1):
        term = 2*q**(i*i)
        if back == "fixed" and i%2:
            lo -= term[1:]
            hi -= term[:-1]
        else:
            lo += term[:-1]
            hi += term[1:]
    tail = 2*q[1:]**((terms+1)**2)/(1-q[1:]**(2*terms+3))
    mass = S*np.diff(np.sqrt(edges))
    return np.array([np.maximum(0., lo-tail), hi+tail])*mass


def weights(edges, d, shoe, plate, cycles=10):
    """Adjoint bounds by remaining time, including partial lag intervals."""
    a, b = edges[:-1], edges[1:]
    v = d/T
    # Unfold each overlap about its insulated outer edge. The old
    # moving edge minimizes retained mass on either surface.
    keep = np.maximum(0., 1-.5*(erfc(v*np.sqrt(a/(4*D)))
                                 +erfc((2*(L-d)+v*a)/np.sqrt(4*D*b))))
    small, large = shoe+plate
    eta = large.sum()
    if eta >= 1.:
        raise ValueError("surface contraction unresolved")
    lo = np.zeros_like(a)
    hi = np.ones_like(a)
    for _ in range(cycles):
        # Age bin i minus lag bin j intersects ages i-j-1 and i-j.
        low = np.minimum(lo[:-1], lo[1:])
        high = np.maximum(hi, np.r_[0., hi[:-1]])
        lo = np.maximum(lo, 1-np.convolve(large, high)[:len(a)])
        hi[1:] = np.minimum(hi[1:], 1-np.convolve(small*keep, low)[:len(low)])
    return lo, hi, eta


def slab(distance=.002, share=.8723134332533325, shoe_m=.02, plate_m=.001,
         plate_back="insulated", panels=2048):
    if (not 2*YIELD < distance <= L or not 0. <= share <= 1.
            or type(panels) is not int or panels < 2):
        raise ValueError("stroke above twice yield, unit share and at least two panels required")
    v = distance/T
    ramp = YIELD/v
    edges = np.linspace(0., T, panels+1)
    s = images(edges, shoe_m, "insulated")
    p = images(edges, plate_m, plate_back)
    lo, hi, eta = weights(edges, distance, s, p)
    # Resolve the first contact with a different grid in square-root lag.
    cuts = T*np.linspace(0., 1., panels+1)**2
    a, b = cuts[:-1], cuts[1:]
    s = images(cuts, shoe_m, "insulated")
    p = images(cuts, plate_m, plate_back)
    # Integrate the weight bounds over possible remaining source ages.
    dt = T/panels
    lower = np.interp(T-2*ramp-b, edges, dt*np.r_[0., np.cumsum(lo)])
    upper = np.interp(T-2*ramp-a, edges, dt*np.r_[0., np.cumsum(hi)])
    sigma = np.sqrt(4*D*b)
    loss_hi = average_tail(v*a, sigma)
    loss_lo = np.r_[0., average_tail(v*b[1:], sigma[:-1])]
    # Account for folding near zero and for the opposite edge.
    reflection = sigma/(4*v*np.sqrt(np.pi))*np.exp(-(v*a/sigma)**2)
    far = .5*erfc((L-distance)/sigma)
    sheet_loss = erfc(max(0., L-distance-2*YIELD)/sigma)
    power = CAP*L*YIELD*v
    # Unit shares. Startup is a ramp of equal integrated width ramp/2.
    shoe = power*np.array([s[0] @ ((1-loss_hi-far)*lower),
                           s[1] @ ((1-loss_lo)*upper+reflection+ramp/2)])
    plate = power*np.array([p[0] @ ((1-sheet_loss)*lower), p[1] @ (upper+ramp/2)])
    net = share*shoe-(1-share)*plate[::-1]
    den = plate+shoe[::-1]
    if np.any(den <= 0.):
        raise ValueError("overlap unresolved")
    return dict(distance_m=distance, share=share, shoe_m=shoe_m, plate_m=plate_m, plate_back=plate_back,
                panels=panels, contraction=float(eta), unit_shoe_J=shoe.tolist(),
                unit_plate_J=plate.tolist(), shoe_out_J=net.tolist(),
                zero_share=(plate/den).tolist(), excludes_zero=bool(net[0]>0 or net[1]<0))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panels", type=int, default=2048)
    parser.add_argument("--distance", type=float, default=.002)
    parser.add_argument("--share", type=float, default=.8723134332533325)
    parser.add_argument("--shoe-m", type=float, default=.02)
    parser.add_argument("--plate-m", type=float, default=.001)
    parser.add_argument("--plate-back", choices=["insulated", "fixed"], default="insulated")
    print(json.dumps(slab(**vars(parser.parse_args())), allow_nan=False))
