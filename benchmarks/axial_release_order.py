"""Order of three coupled releases near a simultaneous continuum entry."""
import argparse
from itertools import combinations, product
import json
import math

import numpy as np

from .axial_branch import check
from .axial_defect import BETA, H
from .axial_reversal import tip_deficit
from .shoe_free_bath import rise_bounds


def _linear(M, box):
    return np.maximum(M, 0.) @ box+np.minimum(M, 0.) @ box[:, ::-1]


def branches(hot, cold):
    """Project drive intervals onto all active force coordinates."""
    for count in range(1, 4):
        for active in combinations(range(3), count):
            inverses = []
            for diagonal in product((0., 400*321*BETA), repeat=count):
                inv = np.zeros((count, 3))
                inv[:, active] = np.linalg.inv(H[np.ix_(active, active)]-np.diag(diagonal))
                inverses.append(inv)
            yield active, _linear(np.array(inverses), hot), _linear(np.array(inverses), cold)


def _order(hot, cold):
    # At release t of rod i, t measured from reversal in units of delay,
    # F_A = (H_AA - D)^-1 (average_hot - t average_cold) * delay.
    # One row must vanish. Bound its linear fractional root at each
    # diagonal corner before taking the outer hull.
    windows = [[] for _ in range(3)]
    for active, rise, fall in branches(hot, cold):
        if min(rise.min(), fall.min()) <= 0:
            raise ArithmeticError("cannot establish strict zero directions")
        if len(active) == 3:
            peak = np.column_stack((rise[:, :, 0].min(axis=0), rise[:, :, 1].max(axis=0)))
        for j, rod in enumerate(active):
            windows[rod].append(((rise[:, j, 0]/fall[:, j, 1]).min(),
                                 (rise[:, j, 1]/fall[:, j, 0]).max(), active))

    lower, upper = np.zeros(3), np.full(3, np.inf)
    for _ in range(4):
        for i, choices in enumerate(windows):
            # A rod strictly earlier is absent, one strictly later is present.
            possible = [(a,b) for a,b,mask in choices if all(
                (upper[k] >= lower[i] if k in mask else lower[k] <= upper[i])
                for k in range(3))]
            if not possible:
                raise ArithmeticError("inconsistent release ordering")
            lower[i] = min(a for a,b in possible)
            upper[i] = max(b for a,b in possible)
    return peak, np.column_stack((lower, upper))


def study(delay_s=1e-6, hot_K=(320., 318., 316.), cold_K=(280., 294., 298.)):
    baths = np.asarray([hot_K, cold_K], float)
    if (baths.shape != (2,3) or not np.isfinite(baths).all() or
            not (316 <= min(baths[0]) <= max(baths[0]) <= 320 and
                 280 <= min(baths[1]) <= max(baths[1]) <= 298 and 0 < delay_s <= 1e-5)):
        raise ValueError("use hot baths 316–320 K, cold 280–298 K and delay (0,10] us")
    hot, cold = baths
    scale = (hot-300)/20
    gaps = 400*scale[:, None]*np.array(rise_bounds(6.))
    if gaps.min() < 2000 or not check()["sufficient"]:
        raise ArithmeticError("branch check failed")
    cap = .02
    h = 4000+100*cap
    horizon = 3*delay_s
    kernel = 2*math.sqrt(horizon/(math.pi*1e7))*(1+2*math.exp(-40/horizon)/(1-math.exp(-40/horizon)))
    # Compare with detached heating of each rod on its own hot bath.
    x = math.exp(-BETA*cap)
    drop = kernel*(h*(320-cold*x)+4000*20)
    tip0 = hot-scale*tip_deficit(6., 8)[1]
    tip1 = hot-scale*tip_deficit(6+horizon, 8)[0]
    top = tip1+kernel*100*cap*20
    bottom = tip0-drop
    heating = .02*np.column_stack((4000*(hot*x-top), h*(hot-bottom)))
    cooling = .02*np.column_stack((4000*(bottom-cold), h*(top-cold*x)))
    # Also cover physical drives in the differentiated balance,
    # obtained by multiplying each transformed drive by exp(beta F).
    heating[:, 1] /= x
    cooling[:, 1] /= x
    peak, windows = _order(heating, cooling)
    if (drop.max() >= 2 or peak.max()*delay_s >= cap or windows.max() >= 2):
        raise ArithmeticError("comparison does not close")
    return dict(gap_nm=gaps.tolist(), delay_s=delay_s, hot_K=hot.tolist(), cold_K=cold.tolist(),
                peak_N=(peak*delay_s).tolist(), after_switch_s=(windows*delay_s).tolist(),
                before=[[i,j] for i,j in product(range(3), repeat=2) if windows[i,1] < windows[j,0]])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--delay-s", type=float, default=1e-6)
    p.add_argument("--hot-K", nargs=3, type=float, default=(320.,318.,316.))
    p.add_argument("--cold-K", nargs=3, type=float, default=(280.,294.,298.))
    print(json.dumps(study(**vars(p.parse_args())), allow_nan=False))
