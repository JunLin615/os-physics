"""Bound the spatial allocation of nonnegative work along affine chords."""
import json

import numpy as np

from .shoe_partner_work import crossing, sources


def allocation(rows, bins=8, share=.5):
    r = sources(rows, share, bins=bins)
    ref = np.asarray(r["platen_bins_J"])
    moving = np.asarray(r["moving_platen_bins_J"])
    radius = np.asarray(r["moving_radius_J"])
    shift = moving.sum(axis=0)-ref.sum(axis=0)
    return dict(bins=bins, share=share, centre_J=moving.sum(axis=0).tolist(),
                shift_J=shift.tolist(), radius_J=radius.sum(axis=0).tolist(),
                max_bin_balance_J=float(abs((moving-ref).sum(axis=1)).max()),
                excluded_nodes=np.flatnonzero(abs(shift)>radius.sum(axis=0)).tolist())


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bins", nargs="+", type=int, default=[2, 4, 8])
    args = parser.parse_args()
    data = crossing(0, reentry="carried")
    for n in args.bins:
        print(json.dumps([allocation(data[:j], n) for j in (2, 3)], allow_nan=False), flush=True)
