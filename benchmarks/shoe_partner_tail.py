"""Fixed-clock transverse truncation bound for reset-minus-carried heat."""
import argparse
import json

import numpy as np

from .shoe_partner_cosine import CAP, L, YIELD, study


def leakage(n):
    """Bound the overlap projection of high coefficients C/k onto j<n, per C."""
    j = np.arange(1, n)
    H = np.r_[0., np.cumsum(1/np.arange(1, 2*n))]
    # Product-to-sum gives 2k/(pi*(k²-j²)). Telescope after division
    # by k. For j=0 one cosine alone remains anchored at an outer edge.
    return np.r_[np.sqrt(2)/np.pi*(1/n+1/n**2), (H[n+j-1]-H[n-j-1])/(np.pi*j)]


def bound(n, distance, share, jump):
    """Conditional on the exact finite-mode midpoint solution and a jump bound."""
    if (type(n) is not int or n < 1 or not 0. <= jump < np.inf
            or not 0. <= share <= 1. or not 2*YIELD < distance <= L):
        raise ValueError("positive mode count, finite nonnegative jump and valid heat inputs required")
    h, duration = 1e4, .001
    scale = h*duration*L**2
    q = CAP*(distance/duration)*YIELD/L
    # Uniform temporal L1 gains of each impulse kernel. For k>=n
    # use the infinite-time limits A/k and B/k².
    A, B = L/(np.pi*10), L**2/(np.pi**2*1e-5*1e3)
    k = np.arange(1, n+1)
    s0, p0 = 2*np.sqrt(duration/(np.pi*1e7)), duration/1e3
    shoe = np.r_[s0, np.minimum(s0, A/k)]
    plate = np.r_[p0, np.minimum(p0, B/k**2)]
    eta = h*(s0+p0)
    # r is the omitted response to the finite solution's net source.
    # Bound |r_s,k|+|r_p,k| by C/k and its two L² norms by R in sum.
    C = np.sqrt(2)*(A*(q*share+h*jump)+B/n*(q*(1-share)+h*jump))
    tail = np.sqrt(1/n+1/n**2)
    R = C*tail
    low = C*leakage(n)
    # z = H G r. Low modes see leakage only. High modes see at most
    # the entire jump norm. The high-mode convolution norm is bounded
    # by the gain at n since each kernel decreases with mode number.
    forcing = h*np.r_[low, R]
    z = np.linalg.norm(shoe*forcing)+np.linalg.norm(plate*forcing)
    # The mean tests each body's jump against the overlap indicator.
    indicator = np.r_[1., np.sqrt(2)/np.pi/np.arange(1, n), np.sqrt(2)/np.pi*tail]
    direct = scale*low[0]
    once = scale*(indicator @ ((shoe+plate)*forcing))
    rest = scale*eta*z/(1-eta)
    return dict(contraction=float(eta), direct_J=float(direct), first_exchange_J=float(once),
                remaining_J=float(rest), radius_J=float(direct+once+rest))


def compare(count=32, bins=128, distance=.002, share=.8723134332533325):
    row = study(count, bins, distance, share)["reset_minus_carried"]
    jump = row["peak_jump_rms_K"]
    centre = row["shoe_out_J"]
    r = bound(count, distance, share, jump)
    return dict(count=count, bins_after_ramp=bins, distance_m=distance, share=share,
                peak_jump_rms_K=jump, shoe_out_J=centre, spatial_tail=r,
                excludes_zero=abs(centre)>r["radius_J"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--count", type=int, default=32)
    parser.add_argument("--bins", type=int, default=128)
    parser.add_argument("--distance", type=float, default=.002)
    parser.add_argument("--share", type=float, default=.8723134332533325)
    print(json.dumps(compare(**vars(parser.parse_args())), allow_nan=False))
