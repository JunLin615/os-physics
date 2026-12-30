"""All transverse modes on the midpoint clock via reflected impulse fractions."""
import argparse
import json

import numpy as np
from scipy.special import erfc

from .shoe_partner_continuous import D, H, T, continuous
from .shoe_partner_cosine import study
from .shoe_partner_square import CAP, L, YIELD


def tails(distance, a, b):
    """Lower and upper Gaussian right-tail probabilities for lags in [a,b]."""
    positive = a > 0.
    lo = .5*erfc(distance/np.sqrt(4*D*np.where(positive, a, 1.)))
    return np.where(positive, lo, 0.), .5*erfc(distance/np.sqrt(4*D*b))


def clock(distance=.002, share=.8723134332533325, bins=128, splits=8):
    """All-mode enclosure with one ramp bin and bins equal intervals after it."""
    if (type(bins) is not int or bins < 1 or type(splits) is not int or splits < 1
            or not 2*YIELD < distance <= L or not 0. <= share <= 1.):
        raise ValueError("positive counts, stroke above twice yield and unit share required")
    speed = distance/T
    ramp = YIELD/speed
    edge = np.r_[ramp, np.linspace(2*ramp, T, bins+1)]
    dt = np.diff(edge)
    if np.any(dt <= 0.):
        raise ValueError("time grid unresolved at floating precision")
    mid = edge[:-1]+dt/2
    offset = distance-speed*mid
    work = CAP*L*YIELD*speed*dt
    work[0] *= .5
    # Future effect of unit transfer at midpoint i, on its whole overlap.
    # Include i itself. Sweep backward for scalar lower and upper estimates.
    low = np.zeros_like(mid)
    high = np.ones_like(mid)
    free = np.zeros((2, 2))
    coupled = np.zeros_like(free)
    contraction = 0.
    for i in range(bins, -1, -1):
        t = mid[i:, None]
        u = offset[i:, None]
        left = np.maximum(0., t-edge[i+1])
        right = t-edge[i]
        # Resolve short lags with finer spacing near zero.
        cuts = left+(right-left)*np.linspace(0., 1., splits+1)**2
        a, b = cuts[:, :-1], cuts[:, 1:]
        # Quadrature weight dt[j], divided by source duration dt[i].
        ratio = H*dt[i:, None]/dt[i]
        s = ratio*2*(np.sqrt(b)-np.sqrt(a))/np.sqrt(np.pi*1e7)
        p = ratio*(b-a)/1e3
        both = s+p
        eta = both.sum()
        if eta >= 1.:
            raise ValueError("adjoint contraction unresolved for this clock")
        contraction = max(contraction, eta)
        # Unfold at the outer insulated edge. Minimum retained mass
        # occurs at the old moving edge on either body.
        d = offset[i]-u
        keep = np.maximum(0., 1-tails(d, a, b)[1]-tails(2*L-u-offset[i], a, b)[1])
        low[i] = 1-eta
        high[i] = 1-(both*keep*low[i:, None]).sum()
        # Refine lower bound using all later weights and current upper bound.
        low[i] = 1-(both*high[i:, None]).sum()

        # A point on the strip has shoe coordinate in [x,y]. Discard
        # [-u,u] on the free line. Loss increases as the point moves
        # toward zero. Outside |X| <= 2L-u, count all as loss for lo.
        x = offset[i]+YIELD
        y = min(distance, offset[i]+2*YIELD)
        miss_hi = tails(x-u, a, b)[1]-tails(x+u, a, b)[0]
        miss_lo = tails(y-u, a, b)[0]-tails(y+u, a, b)[1]
        s_lo = np.maximum(0., 1-miss_hi-2*tails(2*L-u-y, a, b)[1])
        s_hi = np.minimum(1., 1-miss_lo)
        # Sheet coordinate <= 2Y. Keep only the central image.
        p_lo = 1-2*tails(np.maximum(0., L-u-2*YIELD), a, b)[1]
        lower = np.array([share*s*s_lo, (1-share)*p*p_lo])
        upper = np.array([share*s*s_hi, (1-share)*p])
        free[:, 0] += work[i]*lower.sum(axis=(1, 2))
        free[:, 1] += work[i]*upper.sum(axis=(1, 2))
        coupled[:, 0] += work[i]*(lower*low[i:, None]).sum(axis=(1, 2))
        coupled[:, 1] += work[i]*(upper*high[i:, None]).sum(axis=(1, 2))
    net = coupled[0]-coupled[1, ::-1]
    return dict(distance_m=distance, share=share, bins_after_ramp=bins, splits=splits,
                contraction=float(contraction), work_J=float(work.sum()),
                free_by_body_J=free.tolist(), coupled_by_body_J=coupled.tolist(),
                shoe_out_J=net.tolist(), excludes_zero=bool(net[0]>0 or net[1]<0))


def compare(panels=None, count=None, **kwargs):
    """Separate time and space contrasts at the same intermediate clock."""
    result = clock(**kwargs)
    d, share = result["distance_m"], result["share"]
    interval = np.array(result["shoe_out_J"])
    if panels is not None:
        ref = continuous(d, share, panels)["shoe_out_J"]
        result.update(panels=panels, continuous_J=ref,
                      continuous_minus_clock_J=(ref-interval[::-1]).tolist())
    if count is not None:
        mid = study(count, result["bins_after_ramp"], d, share)["reset_minus_carried"]
        finite = mid["shoe_out_J"]
        result.update(count=count, finite_J=finite,
                      clock_minus_finite_J=(interval-finite).tolist())
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bins", type=int, default=128)
    parser.add_argument("--splits", type=int, default=8)
    parser.add_argument("--distance", type=float, default=.002)
    parser.add_argument("--share", type=float, default=.8723134332533325)
    parser.add_argument("--panels", type=int)
    parser.add_argument("--count", type=int)
    print(json.dumps(compare(**vars(parser.parse_args())), allow_nan=False))
