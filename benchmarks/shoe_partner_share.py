"""Compare local and net transfer signs at fixed cold motion."""
import json

import numpy as np

from .shoe_partner_adjoint import terminal
from .shoe_partner_feedback import thermal_bins
from .shoe_partner_temperature import layout
from .shoe_partner_history import crossing


def _root(first, last):
    if first == last:
        return [0., 1.] if first == 0. else None
    f = -first/(last-first)
    return [f, f] if 0. <= f <= 1. else None


def split(rows, bins=4, order=4):
    # At fixed motion all conductance blocks are independent of the
    # friction heat share. Each thermal response is affine in share.
    trials = []
    for share in (0., 1.):
        legs = thermal_bins(rows, bins, order, share, True)
        n = len(legs[-1]["shoe_K"])
        flows = np.asarray([b["exchange_out_J"][:n] for leg in legs for b in leg["bins"]])
        trials.append(flows)
    a, b = trials
    root = _root(a.sum(), b.sum())
    result = dict(bins=bins, order=order, net_zero_share=root,
                  endpoint_out_J=[float(a.sum()), float(b.sum())],
                  local_zero_share=[_root(x, y) for x, y in zip(a.sum(axis=0), b.sum(axis=0))])
    # Outgoing heat equals injected shoe heat minus final storage.
    # Thus only the terminal shoe response to platen allocation enters
    # the uncertainty. At unit shoe share this uncertainty vanishes.
    _, _, C, _, _ = layout(rows)
    # At the actual net root, subtracting any multiple of total flow
    # leaves each output unchanged. Remove the nominal slope so the
    # only remaining share dependence scales the allocation error.
    slope = (b-a).sum(axis=0)
    weights = None
    if a.sum() < 0. < b.sum():
        weights = np.eye(n)-slope[:, None]/slope.sum()
    sensitivity = terminal(rows, bins, order, share=0., projected=True,
                           exchange_weights=weights)
    result["sum_of_radii_J"] = float(C[:n] @ sensitivity["radius_K"][:n])
    radius = sensitivity["shoe_storage_radius_J"]
    result["platen_only_radius_J"] = radius
    if a.sum()+radius < 0. < b.sum():
        result["zero_share_bounds"] = [_root(a.sum()+radius, b.sum())[0],
                                       _root(a.sum()-radius, b.sum())[0]]
        lo = result["zero_share_bounds"][0]
        local = np.asarray(sensitivity["weighted_exchange_J"])
        widths = (1-lo)*np.asarray(sensitivity["exchange_radius_J"])
        result["balanced_node_bounds_J"] = np.column_stack([local-widths, local+widths]).tolist()
    else:
        result["balanced_node_bounds_J"] = None
        result["zero_share_bounds"] = None
    if root:
        q = root[0]
        flows = (1-q)*a+q*b
        result.update(share=q, net_J=float(flows.sum()), per_bin_J=flows.sum(axis=1).tolist(),
                      per_node_J=flows.sum(axis=0).tolist(),
                      absolute_J=float(abs(flows).sum()))
    return result


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bins", nargs="+", type=int, default=[4])
    args = parser.parse_args()
    data = crossing(0, reentry="carried")
    for count in args.bins:
        print(json.dumps(split(data, count), allow_nan=False), flush=True)
