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


def branches(hot, cold, offsets):
    """Project drive intervals onto all active force coordinates."""
    for count in range(1, 4):
        for active in combinations(range(3), count):
            inverses = []
            for diagonal in product((0., 400*321*BETA), repeat=count):
                inv = np.zeros((count, 3))
                inv[:, active] = np.linalg.inv(H[np.ix_(active, active)]-np.diag(diagonal))
                inverses.append(inv)
            M = np.array(inverses)
            yield active, _linear(M, hot), _linear(M, cold), M @ offsets.T


def _order(hot, cold, offsets, lead):
    # At release t of rod i, t measured from reversal in units of delay,
    # F_A/delay = (H_AA - D)^-1 ((1+lead) average_hot - initial_slack/delay
    #                             - t average_cold).
    # One row must vanish. Bound its linear fractional root at each
    # diagonal corner before taking the outer hull.
    windows = [[] for _ in range(3)]
    entry = [[] for _ in range(3)]
    cap = 0.
    for active, rise, fall, bias in branches(hot, cold, offsets):
        if min(rise.min(), fall.min()) <= 0:
            raise ArithmeticError("cannot establish strict zero directions")
        low = (1+lead)*rise[:, :, 0]-bias.max(axis=2)
        high = (1+lead)*rise[:, :, 1]-bias.min(axis=2)
        cap = max(cap, high.max())
        if len(active) == 3:
            if low.min() <= 0:
                raise ArithmeticError("all three loads not established at reversal")
            peak = np.column_stack((low.min(axis=0), high.max(axis=0)))
        for j, rod in enumerate(active):
            entry[rod].append((max(0., (bias[:, j].min(axis=1)/rise[:, j, 1]).min()),
                               (bias[:, j].max(axis=1)/rise[:, j, 0]).max(), active))
            windows[rod].append((max(0., (low[:, j]/fall[:, j, 1]).min()),
                                 (high[:, j]/fall[:, j, 0]).max(), active))
    return peak, _prune(windows, False), _prune(entry, True)-lead, cap


def _prune(windows, entering):
    lower, upper = np.zeros(3), np.full(3, np.inf)
    for _ in range(4):
        for i, choices in enumerate(windows):
            # For release the earlier rod is absent. For entry it is present.
            possible = [(a,b) for a,b,mask in choices if all(
                (upper[k] >= lower[i] if (k in mask) != entering else lower[k] <= upper[i])
                for k in range(3)) and a <= b]
            if not possible:
                raise ArithmeticError("inconsistent release ordering")
            lower[i] = min(a for a,b in possible)
            upper[i] = max(b for a,b in possible)
    return np.column_stack((lower, upper))


def study(delay_s=1e-6, hot_K=(320., 318., 316.), cold_K=(280., 294., 298.),
          gap_vertices_pm=None):
    baths = np.asarray([hot_K, cold_K], float)
    if (baths.shape != (2,3) or not np.isfinite(baths).all() or
            not (316 <= min(baths[0]) <= max(baths[0]) <= 320 and
                 280 <= min(baths[1]) <= max(baths[1]) <= 298 and 1e-12 <= delay_s <= 1e-5)):
        raise ValueError("use hot baths 316–320 K, cold 280–298 K and delay 1 ps to 10 us")
    hot, cold = baths
    scale = (hot-300)/20
    gaps = 400*scale[:, None]*np.array(rise_bounds(6.))
    vertices = np.asarray([[0.]*3] if gap_vertices_pm is None else gap_vertices_pm, float)
    if (vertices.ndim != 2 or not len(vertices) or vertices.shape[1] != 3 or
            not np.isfinite(vertices).all() or abs(vertices).max() > 10):
        raise ValueError("give gap correction triples within +/-10 pm")
    if gaps.min()+.001*vertices.min() < 2000 or not check()["sufficient"]:
        raise ArithmeticError("branch check failed")
    cap = .02
    h = 4000+100*cap
    # Reach backwards until detached mean growth covers every negative
    # gap change. Integrate positive tip deficits, avoiding subtraction
    # of two nearly equal expansions. Normalize displacements by delay.
    rate = 80*scale*tip_deficit(6., 8)[0]
    earlier = 1.01*max(0., np.max(-vertices*.001/rate))
    lead = earlier/delay_s
    extent = 80*scale*tip_deficit(6-earlier, 8)[1]
    offsets = np.vstack([vertices*(.001/delay_s)+lead*np.where(mask, rate, extent)
                         for mask in product((False, True), repeat=3)])
    horizon = 3*delay_s+earlier
    kernel = 2*math.sqrt(horizon/(math.pi*1e7))*(1+2*math.exp(-40/horizon)/(1-math.exp(-40/horizon)))
    # Compare with detached heating of each rod on its own hot bath.
    x = math.exp(-BETA*cap)
    drop = kernel*(h*(320-cold*x)+4000*20)
    tip0 = hot-scale*tip_deficit(6-earlier, 8)[1]
    tip1 = hot-scale*tip_deficit(6+horizon, 8)[0]
    top = tip1+kernel*100*cap*20
    bottom = tip0-drop
    heating = .02*np.column_stack((4000*(hot*x-top), h*(hot-bottom)))
    cooling = .02*np.column_stack((4000*(bottom-cold), h*(top-cold*x)))
    # Also cover physical drives in the differentiated balance,
    # obtained by multiplying each transformed drive by exp(beta F).
    heating[:, 1] /= x
    cooling[:, 1] /= x
    peak, windows, entry, limit = _order(heating, cooling, offsets, lead)
    if (drop.max() >= 2 or limit*delay_s >= cap or windows.max() >= 2):
        raise ArithmeticError("comparison does not close")
    return dict(gap_nm=gaps.tolist(), gap_vertices_pm=vertices.tolist(),
                entry_relative_to_6s_s=(entry*delay_s).tolist(), delay_s=delay_s, hot_K=hot.tolist(), cold_K=cold.tolist(),
                peak_N=(peak*delay_s).tolist(), after_switch_s=(windows*delay_s).tolist(),
                before=[[i,j] for i,j in product(range(3), repeat=2) if windows[i,1] < windows[j,0]])


def common(bounds, panels=1, **settings):
    """Check the same offset on every rod, retaining order within each panel."""
    if type(panels) is not int or panels < 1 or not -10 <= bounds[0] <= bounds[1] <= 10:
        raise ValueError("positive subdivision count and ordered bounds within +/-10 pm required")
    edges = np.linspace(*bounds, panels+1)
    rows = [study(gap_vertices_pm=[[a]*3, [b]*3], **settings)
            for a, b in zip(edges, edges[1:])]
    before = [pair for pair in rows[0]["before"] if all(pair in r["before"] for r in rows)]
    result = dict(common_pm=list(bounds), before=before, panels=rows)
    for key in ("entry_relative_to_6s_s", "after_switch_s", "peak_N"):
        values = np.array([r[key] for r in rows])
        result[key] = np.column_stack((values[:, :, 0].min(axis=0),
                                       values[:, :, 1].max(axis=0))).tolist()
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--delay-s", type=float, default=1e-6)
    p.add_argument("--hot-K", nargs=3, type=float, default=(320.,318.,316.))
    p.add_argument("--cold-K", nargs=3, type=float, default=(280.,294.,298.))
    p.add_argument("--gap-vertices-pm", action="append", nargs=3, type=float)
    p.add_argument("--common-pm", type=float, nargs=2)
    p.add_argument("--panels", type=int)
    args = vars(p.parse_args())
    bounds, panels = args.pop("common_pm"), args.pop("panels")
    if bounds is None:
        if panels is not None:
            p.error("--panels requires --common-pm")
        output = study(**args)
    else:
        if args.pop("gap_vertices_pm") is not None:
            p.error("choose either a common interval or explicit vertices")
        output = common(bounds, 1 if panels is None else panels, **args)
    print(json.dumps(output, allow_nan=False))
